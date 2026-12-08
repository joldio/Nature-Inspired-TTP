import argparse
import os
import math
import random
import time
import numpy as np
import scipy.spatial as cKDTree

#for LKH
import subprocess
import tempfile
from pathlib import Path

class Instance:
    """Reads an instance of the TTP file and gets all variables
    """
    def __init__(self, path):
        self.path = path
        header, coords, items = {}, [], []
        section = None
        with open(path, 'r') as f:
            for raw in f:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith('NODE_COORD_SECTION'):
                    section = "nodes"
                    continue
                if line.startswith('ITEMS SECTION'):
                    section = "items"
                    continue
                if section is None:
                    key, _, value = line.partition(':')
                    header[key.strip()] = value.strip()
                elif section == "nodes":
                    _, x, y = line.split()
                    coords.append((float(x), float(y)))
                else:
                    _, p, w, c = line.split()
                    # 0 based city
                    items.append((float(p), float(w), int(c) - 1))

        self.name = header.get("PROBLEM NAME", os.path.basename(path))
        self.n = int(header["DIMENSION"])
        self.m = int(header["NUMBER OF ITEMS"])
        self.capacity = float(header["CAPACITY OF KNAPSACK"])
        self.vmin = float(header["MIN SPEED"])(1/inst.vmax)
        self.vmax = float(header["MAX SPEED"])
        self.R = float(header["RENTING RATIO"])
        self.nu = (self.vmax - self.vmin) / self.capacity

        self.coords = np.array(coords)
        items = np.array(items)
        self.profit = items[:, 0]
        self.weight = items[:, 1]
        self.item_city = items[:, 2].astype(int)

        # Precompute items at each city for faster packing
        self.items_at_city = [[] for _ in range(self.n)]
        for i, c in enumerate(self.item_city):
            self.items_at_city[c].append(i)

    def dist(self, a, b):
        """CEIL_2D distance between city arrays (or scalars) a and b.
        """
        d = self.coords[a] - self.coords[b]
        return np.ceil(np.hypot(d[..., 0], d[..., 1]))

def leg_lengths(inst, tour):
    """Distance of each leg: tour[k] to tour[k+1], last leg back to tour[0].
    """
    return inst.dist(tour, np.roll(tour, -1))

def evaluate(inst, tour, picked, legs=None, generous=False, penalise=False):
    penalise = True
    """profit - R * time. `picked` is a boolean array over items.
    Returns -inf if the knapsack is over capacity.
    """
    if legs is None:
        legs = leg_lengths(inst, tour)
    idx = np.flatnonzero(picked)
    city_w = np.bincount(inst.item_city[idx], weights=inst.weight[idx], minlength=inst.n)
    w_along = np.cumsum(city_w[tour]) #weight along the tour, at each city
    
    # Sometimes, especially for initial generation, we don't want to totally exclude invalid solutions
    # While exceeding capacity should obviously be discouraged, the current objective function penalises this itself, so it will weed out excess by nature.
    excess = np.maximum(0, np.max(w_along) - inst.capacity)
    if excess > 0:
        # return -math.inf
        return -1e9 - excess * 1e6

    # classical weight penalty value
    w = max(w_along[-1]-inst.capacity, 0)
    penalty = 0.9**w
    t = np.sum(legs / (inst.vmax - inst.nu * w_along))

    profit = inst.profit[idx].sum()
    score = profit - inst.R * t
    return score
# Cut of evaluate, just for identifying invalid packs
def validate(inst, tour, picked, legs=None):
    if legs is None:
        legs = leg_lengths(inst, tour)  
    idx = np.flatnonzero(picked)
    city_w = np.bincount(inst.item_city[idx], weights=inst.weight[idx], minlength=inst.n)
    w_along = np.cumsum(city_w[tour]) #weight along the tour, at each city
    excess = np.maximum(0, np.max(w_along) - inst.capacity)
    if excess > 0:
        return False
    return True

# Generic greedy packing function.
def pack(inst, tour, legs=None, theta=1.0):
    """Score items by profit^theta / (weight^theta * distance still to carry),
    add them in that order in chunks, halving the chunk when a chunk makes the
    objective worse.
    """
    if legs is None:
        legs = leg_lengths(inst, tour)

    # remaining distance from position k back to the start
    dist_to_end = np.cumsum(legs[::-1])[::-1]
    pos = np.empty(inst.n, dtype=int)
    pos[tour] = np.arange(inst.n)
    d_item = dist_to_end[pos[inst.item_city]]

    score = inst.profit ** theta / (inst.weight ** theta * d_item)
    order = np.argsort(-score)

    picked = np.zeros(inst.m, dtype=bool)
    # true problem is evaluated in this step.
    best = evaluate(inst, tour, picked, legs)
    W = 0.0
    i = 0
    chunk = max(1, inst.m // 20)
    while chunk >= 1 and i < len(order):
        added, j = [], i
        while j < len(order) and len(added) < chunk:
            it = order[j]
            if W + inst.weight[it] <= inst.capacity:
                added.append(it)
                W += inst.weight[it]
            j += 1
        if not added:
            break
        picked[added] = True
        # this is also the true problem evaluator, hmm.
        val = evaluate(inst, tour, picked, legs)
        if val > best:
            best, i = val, j
        else:               # try smaller chunk
            picked[added] = False
            W -= inst.weight[added].sum()
            chunk //= 2
    return picked, best

# Chaotic packing evaluator that forces solutions within budget by randomly switching more and more of the binary array off until valid
def burn_pack(inst, tour, pack, rng, legs = None):
    len = inst.m
    if legs is None:
        legs = leg_lengths(inst, tour)
    valid = validate(inst, tour, pack, legs)
    burned_bag = pack
    burn_p = 0.01
    while not valid:
        b_mask = rng.random(len) < burn_p
        # eliminate...
        burned_bag[b_mask] = 0
        burn_p += 0.01
        valid = validate(inst, tour, burned_bag, legs)
    return burned_bag
    
def best_packing(inst, tour, thetas=(1.0,)):
    """Try the tour in both directions (and several thetas); keep the best.
    """
    best = (None, None, -math.inf)
    rev = np.concatenate(([tour[0]], tour[1:][::-1]))
    for t in (tour, rev):
        legs = leg_lengths(inst, t)
        for th in thetas:
            # this is where the packing is done.
            picked, val = pack(inst, t, legs, th)
            if val > best[2]:
                best = (t, picked, val)
    return best

# Based on the formula defined by "improving efficiency of heuristics for the large scale traveling thief problem"
def TTP_Centric_Pack(inst, tour):
    legs = leg_lengths(inst, tour)
    etip = pack_idx(inst, 1, tour, legs)
    legs_to_end = np.cumsum(legs[::-1])[::-1]
    pass

# Pack based on three criteria
def pack_idx(inst, idx, tour, city_dists):
    itemcity = inst.item_city[idx]
    # get the position of the item's city in the tour
    item_city_dist = city_dists[itemcity]
    # empty tour increased time
    etit = item_city_dist * ((1/(inst.vmax-(inst.nu*inst.weight[idx])))-(1/inst.vmax))

    # worst-case increased time
    wcit = (lambda W: item_city_dist * (
        (1/(inst.vmax-(inst.nu*(W + inst.weight[idx]))))-
        (1/(inst.vmax-(inst.nu*inst.weight[idx])))
        ))

    # expected increased time given a total weight
    eittl = (lambda l, W: 1-(l/np.sum(legs))*W)

    


    return False
    
def 

def bitflip(inst, tour, picked, value, deadline):
    """Local search: flip each item in random order, keep the flip if it improves the objective.
    """
    legs = leg_lengths(inst, tour)
    W = inst.weight[picked].sum()
    improved = True
    while improved and time.time() < deadline:
        improved = False
        for i in np.random.permutation(inst.m):
            if time.time() > deadline:
                break
            if not picked[i] and W + inst.weight[i] > inst.capacity:
                continue
            picked[i] = not picked[i]
            v = evaluate(inst, tour, picked, legs)
            if v > value:
                value, improved = v, True
                W += inst.weight[i] if picked[i] else -inst.weight[i]
            else:
                picked[i] = not picked[i]
    return picked, value


class ACO:
    def __init__(self, inst, n_ants=20, alpha=1.0, beta=3.0, rho=0.1, k=15):
        self.inst = inst
        self.n_ants, self.alpha, self.beta, self.rho = n_ants, alpha, beta, rho
        n = inst.n
        # candidate list: k nearest neighbours for each city
        k = min(k, n - 1)
        _, nn = cKDTree.cKDTree(inst.coords).query(inst.coords, k=k + 1)
        self.cand = nn[:, 1:]
        self.eta = 1.0 / (inst.dist(np.arange(n)[:, None], self.cand) + 0.1)
        self.tau_max, self.tau_min = 1.0, 1.0 / (2 * n)
        self.tau = np.full((n, n), self.tau_max)

    def build_tour(self):
        inst, n = self.inst, self.inst.n
        visited = np.zeros(n , dtype=bool)
        tour = np.empty(n, dtype=np.uint16)
        cur = 0
        tour[0], visited[0] = 0, True
        for step in range(1, n):
            cands = self.cand[cur]
            free = ~visited[cands]
            if free.any():
                c = cands[free]
                w = (self.tau[cur, c] ** self.alpha) * (self.eta[cur][free] ** self.beta)
                nxt = c[np.searchsorted(np.cumsum(w), random.random() * w.sum())]
            else:       # all neighbours visited, pick nearest unvisited city
                rest = np.flatnonzero(~visited)
                nxt = rest[np.argmin(inst.dist(cur, rest))]
            tour[step], visited[nxt] = nxt, True
            cur = nxt
        return tour

    def deposit(self, tour):
        self.tau *= (1 - self.rho)
        a, b = tour, np.roll(tour, -1)
        self.tau[a, b] += self.rho * self.tau_max
        self.tau[b, a] += self.rho * self.tau_max
        np.clip(self.tau, self.tau_min, self.tau_max, out=self.tau)

class MA_TTP:
    def __init__(self, inst, pop_size = 100, seed=0):
        self.rng = np.random.default_rng(seed)

        # initial array of paths, however many there are
        paths = self.generate_paths(inst, pop_size, type="nn", pseed=seed)

        # random packs are too problematic, we need a legitimate packer for the first set of algorithms in order to get started
        packs, scores = self.generate_packs(inst, paths, pop_size, type="purposeful", burn=False)
        
        self.dtype = [('paths', paths.dtype, (inst.n,)), ('packs', packs.dtype, (inst.m,)), ('score', np.float64, (1,)), ]
        init_gen = np.empty(pop_size, dtype=self.dtype)
        init_gen['paths'] = paths
        init_gen['packs'] = packs
        init_gen['score'] = scores
        
        self.inst = inst
        # the generations that the MA will be using
        self.generations = []
        self.pop_size = pop_size
        self.generations.append(init_gen)

    def generate_packs(self, inst, paths, pop_size, type="random", burn=False):
        if type=="random":
            random_packs = self.rng.integers(0, 2, size=(pop_size, inst.m), dtype=np.uint8)
            random_scores = np.empty([pop_size, 1])
            for idx in range(len(paths)):
                if burn:
                    burned_pack = burn_pack(inst, paths[idx], random_packs[idx], self.rng)
                    random_packs[idx] = burned_pack
                score = evaluate(inst, paths[idx], random_packs[idx], generous=True)
                random_scores[idx] = score

            return random_packs, random_scores
        if type=="purposeful":
            purposeful_pack = np.empty((pop_size, inst.m), dtype=np.uint8)
            purposeful_scores = np.empty([pop_size, 1])
            for idx in range(len(paths)):
                pa, score = pack(inst, paths[idx])
                purposeful_pack[idx] = pa
                purposeful_scores[idx] = score
                if burn:
                    burned_pack = burn_pack(inst, paths[idx], purposeful_pack[idx], self.rng)
                    purposeful_pack[idx] = burned_pack
                    purposeful_scores[idx] = evaluate(inst, paths[idx], purposeful_pack[idx], generous=True)
            return purposeful_pack, purposeful_scores

    def generate_paths(self, inst, pop_size, type="random", pseed=0):
        # very fast, very bad paths.
        if type=="random":
            paths = np.tile(np.arange(inst.n, dtype=np.uint32), (pop_size, 1))
            random_paths = self.rng.permuted(paths, axis=1)
            return random_paths
        # great paths from the lkh solver. VERY computationally-intensive compared to alternatives
        if type=="lkh":
            paths = np.empty((pop_size, inst.n), dtype=np.uint32)
            for i in range(pop_size):
                tour = lkh_tour(inst, seed=i+pseed)
                paths[i] = tour
                print("done lkh")
            return paths
        if type=="nn":
            paths = np.empty((pop_size, inst.n), dtype=np.uint32)
            for i in range(pop_size):
                tour = nearest_neighbour_tour(inst, rng=self.rng)
                paths[i] = tour
            return paths
        
    # ordered crossover is for the tours
    def ordered_crossover(self, x1, x2):
        # number of cities
        len = self.inst.n        
        cut1 = self.rng.integers(0, len)
        cut2 = self.rng.integers(0, len)
        # ordering the two randoms selected
        cut1, cut2 = (cut1, cut2) if cut1<cut2 else (cut2, cut1)
        child = np.empty(len, dtype=x1.dtype)
        from_x1 = x1[cut1:cut2]
        child[cut1:cut2] = from_x1
        # which cities literally didn't make the cut. returns an ordered list of cities from x2
        leftover = x2[~np.isin(x2, from_x1, assume_unique=True)]

        # all points before the insertion points are replaced with uncut points from x2
        child[:cut1] = leftover[:cut1]
        # all points after the insertion points are replaced with the remaining uncut points from x2
        child[cut2:] = leftover[cut1:]
        return child

    # onepoint crossover is for the items
    def onepoint_crossover(self, x1, x2):
        # number of sacks
        len = self.inst.m
        cut = self.rng.integers(1, len)
        child = np.empty(len, dtype=x1.dtype)
        # first and second parts are x1 and x2 split by the cut point
        child[:cut] = x1[:cut]
        child[cut:] = x2[cut:]

        return child

    def twoopt_crossover(self, x):
        # number of cities
        len = self.inst.n   
        cut1 = self.rng.integers(0, len)
        cut2 = self.rng.integers(0, len)
        if cut2==cut1:
            cut2+=1
        # ordering the two randoms selected
        cut1, cut2 = (cut1, cut2) if cut1<cut2 else (cut2, cut1)

        child = np.empty(len, dtype=x.dtype)
        child[:cut1] = x[:cut1]
        child[cut1:cut2] = np.flip(x[cut1:cut2])
        child[cut2:] = x[cut2:]
        return child

    # The reference strategy performs 2-opt for all possible combinations and takes the max.
    # Since in some cases we've got more than 30k cities, we'll have to be a little less exhaustive in most cases.
    # x1 in this case is the tour, x2 is the sack, as is necessary for computing the true solution values
    def repeat_twoopt(self, x1, x2, rep_num):
        len = self.inst.n
        strategies = np.empty((rep_num, len), dtype=x1.dtype)
        results = np.empty([rep_num, 1])
        for i in range(rep_num):
            # each run should be uniquely random
            opt_tour = self.twoopt_crossover(x1)
            # finally, we're checking the true score
            result = evaluate(self.inst, opt_tour, x2, generous=True)
            strategies[i] = opt_tour
            results[i] = result
        # sort results by the best
        sort = np.argsort(results)[::-1]
        # returns the number one best strategy
        return strategies[sort][0][0], results[sort][0][0][0]

    # sadly bflip is also very expensive to perform exhaustively, so we've got the same issue. In order to allow for decent flippage, we'll flip a random range of bits equal to a percentage of the total.
    def repeat_bflip(self, x1, x2, rep_num, flip_p):
        len = self.inst.m
        strategies = np.empty((rep_num, len), dtype=x2.dtype)
        results = np.empty([rep_num, 1])
        for i in range(rep_num):
            flip_mask = self.rng.random(len) < flip_p
            flip_pack = x2^flip_mask
            result = evaluate(self.inst, x1, flip_pack, generous=True)
            strategies[i] = flip_pack
            results[i] = result
        
        # sort results by the best
        sort = np.argsort(results)[::-1]
        # returns the number one best strategy
        return strategies[sort][0][0], results[sort][0][0][0]

    def check_unique(self, generation,tour,pack):
        path_matches = np.where(np.all(generation['paths'] == tour, axis=1))[0]
        for idx in path_matches:
            if np.array_equal(generation['packs'][idx], pack):
                return False
        return True

    # Implementation of Memetic Algorithm solver seen in "On investigation of interdependence between sub-problems of the Travelling Thief Problem"
    def solve_TTP(self, generation, offspring=None, p_localsearch=0.05, p_mutate = 0.01, ls_max=1000, depth=50):
        # if offspring:
        #     # very different strategy, making a whole new batch to fight local optima
        #     # new_generation = np.empty(offspring, dtype=self.dtype)
        # else:
        offspring = offspring if offspring else self.pop_size
        new_generation = generation #np.empty(offspring, dtype=self.dtype)
        
        for i in range(offspring):
            Y = []
            # replacement is false, so both parents are guaranteed to be totally different
            p_idx = self.rng.choice(len(generation), size=2,replace=False)
            # each parent is a pair of two arrays, [0] is the permutation of the tour, [1] is picks of the knapsack
            p1 = generation[p_idx[0]]
            p2 = generation[p_idx[1]]

            # two child elements created for the tsp and kp parts of the solution
            newTour = self.ordered_crossover(p1[0], p2[0])
            newPack = self.onepoint_crossover(p1[1], p2[1])
            newScore = None
            # we want to do some light mutation to keep things diverse
            r = self.rng.random()
            if r < p_mutate:
                # Adjusts the new tour using 2-opt, not caring if it's directly better than existing
                newTour = self.twoopt_crossover(newTour)
                # adjusts the new pack using bitflip, same reasoning
                flip_mask = self.rng.random(self.inst.m) < 0.001
                newPack ^= flip_mask

            # check that the new item isn't already represented by the population
            # odds of this are extraordinarily small with larger datasets
            # at this point, we know the new solution is worth adding to our generations set.
            if self.check_unique(generation,newTour,newPack):
                newScore = evaluate(self.inst, newTour, newPack, generous=True)
                Y = [newTour, newPack, newScore]
            
            r = self.rng.random()
            # if the random chance meets threshold for localsearch, which is computationally intensive and greedy, so we only want to do it sometimes for exploitation.
            if r < p_localsearch:
                lsTour = newTour
                lsPack = newPack
                lsScore = newScore if newScore else evaluate(self.inst, lsTour, lsPack)        
                # reference goes on forever until no more improvement. possible to do, but potentially just going to waste a lot of time, so we've got a hard limit of attempts, even if the attempts continue to incrementally
                # improve     
                for i in range(ls_max):
                    optTour, optScore = self.repeat_twoopt(lsTour, lsPack, depth)
                    flipPack, flipScore = self.repeat_bflip(lsTour, lsPack, depth, 0.05)
                    # TODO: add EX operator as well, potentially. Probably not practical on the very large problems, as again we'd be swapping just SO many solutions.
                    # we don't need to do too much here since we've only got two operators in the local searcher
                    # basically, if the best 2-opt outscores the best bitflip, then we use that one, and vice-versa.
                    if optScore>flipScore:
                        nTour = optTour
                        nPack = lsPack
                        nScore = optScore
                    else:
                        nTour = lsTour
                        nPack = flipPack
                        nScore = flipScore
                    # there's definitely a tidier way to do this but it's 4am.
                    if nScore > lsScore:
                        lsTour = nTour
                        lsPack = nPack
                        lsScore = nScore
                    else:
                        # Our new item is the freshly local-searched version of the parent tour.
                        Y = [lsTour, lsPack, lsScore]
                        # loop terminates if we don't see any actual improvement
                        # In the reference implementation, the loop genuinely goes on forever until it stops improving
                        # in order to allow for efficiency over big problems, this is limited to a set threshold
                        # the break may be worth using exclusively
                        break
            # If Y wasn't a duplicate
            if Y:
                struct_Y = np.array([(Y[0], Y[1], Y[2])], dtype=self.dtype)
                # new_generation[i] = struct_Y TODO: FIX OFFSPRING GENERATIONER
                np.append(new_generation, struct_Y, axis=0)
        scores = np.asarray(new_generation['score']).ravel() # [score[0] for score in new_generation["score"]]
        top_n_idx = np.argpartition(scores, -self.pop_size)[-self.pop_size:]
        top_n_idx = top_n_idx[np.argsort(scores[top_n_idx])[::-1]]
        # we want our generation to remain the same size, so we check the scores for all of our chromosomes so far and take the top n strategies.
        # n being the population size, so we maintain the same pop
        pruned_generation = new_generation[top_n_idx]

        
        return pruned_generation

def write_solution(inst, tour, picked, algname, start_time):
    fname = f"{inst.path}.{algname}.{int(start_time * 1000)}"
    with open(fname, "w") as f:
        f.write("[" + ",".join(str(c + 1) for c in tour) + "]\n")
        f.write("[" + ",".join(str(i + 1) for i in np.flatnonzero(picked)) + "]\n")
    return fname

def nearest_neighbour_tour(inst, rng=None):
    """simple nearest neighbour heuristic to get a starting tour
    """
    visited = np.zeros(inst.n, dtype=bool)
    tour, cur = [0], 0
    visited[0] = True
    for _ in range(inst.n -1):
        rest = np.flatnonzero(~visited)
        if rng:
            cur = rest[np.argmin(inst.dist(cur, rest)* rng.uniform(0.9, 1.1, size=rest.shape))]
        else:
            cur = rest[np.argmin(inst.dist(cur, rest))]
        visited[cur] = True
        tour.append(cur)
    return np.array(tour, dtype=np.uint32)


def lkh_tour(inst, runs = 1, lkh_bin = "LKH-3.0.15/LKH", seed=0, max_trials = 50):
    """tour using an lkh solver which should provide a pretty strong starting tour."""
    coords = inst.coords
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        tsp_file = tmp / "problem.tsp"
        par_file = tmp / "problem.par"
        out_file = tmp / "tour.out"

        with tsp_file.open("w") as f:
            f.write(f"NAME: tsp\nTYPE: TSP\nDIMENSION: {len(coords)}\n")
            f.write("EDGE_WEIGHT_TYPE: EXACT_2D\nNODE_COORD_SECTION\n")
            for i, (x, y) in enumerate(coords, start=1):
                f.write(f"{i} {x} {y}\n")
            f.write("EOF\n")

        with par_file.open("w") as f:
            f.write(f"PROBLEM_FILE = {tsp_file}\n")
            f.write(f"OUTPUT_TOUR_FILE = {out_file}\n")
            f.write(f"RUNS = {runs}\n")
            f.write(f"SEED = {seed}\n")
            f.write(f"MAX_TRIALS = {max_trials}\n")
            
        # Run LKH executable
        try:
            subprocess.run([lkh_bin, str(par_file)], check=True, stdout=subprocess.DEVNULL)
        except subprocess.CalledProcessError as e:
            print("Return code:", e.returncode)
            print("STDOUT:\n", e.stdout.decode() if e.stdout else "")
            print("STDERR:\n", e.stderr.decode() if e.stderr else "")

        # 4. Parse TOUR_SECTION from output file
        tour = []
        in_tour = False
        for line in out_file.read_text().splitlines():
            line = line.strip()
            if line == "TOUR_SECTION":
                in_tour = True
                continue
            if in_tour:
                node = int(line)
                if node == -1:
                    break
                tour.append(node - 1)  # Convert 1-indexed to 0-indexed
        return tour


def solve(path, time_limit=600, seed=0, algname="ACOTTP"):
    """Solves a TTP instance using Ant Colony Optimization and local search.
    """
    start = time.time()
    deadline = start + time_limit - 15
    random.seed(seed)
    np.random.seed(seed)

    inst = Instance(path)
    aco = ACO(inst)

    best_tour, best_picked, best_val = best_packing(inst, lkh_tour(inst))
    print(f"lkh start: {best_val:.1f}")

    it = 0

    while time.time() < deadline - 0.2 * time_limit:
        it += 1
        it_best = (None, None, -math.inf)

        # this is where i can meaningfully change. right now, aco optimises only for solving the TSP, and then we just perform a greedy packing based on whatever the aco attempted
        # instead, how about aco produces a number of tours, then a GA is initialised with each of those tours and the basic packing as the parameters?
        # it feels like it might be tidier overall to just straight up plug in a memetic algorithm instead.
        for _ in range(aco.n_ants):
            # so we do the packing for every single ant
            sol = best_packing(inst, aco.build_tour())
            if sol[2] > it_best[2]:
                it_best = sol
        # if a tour generated by the aco beats the current best, then we print that tour and its success.
        if it_best[2] > best_val:
            best_tour, best_picked, best_val = it_best
            print(f"iter {it:4d}  new best {best_val:.1f}  "
                  f"({time.time() - start:.0f}s)")
        # deposit the best tour of this iteration every 5 iterations, otherwise deposit the best tour overall
        aco.deposit(best_tour if it % 5 == 0 else it_best[0])

    # the final result comes from a collection of arbitrary packing thetas which flatly influence the greedy packing 
    # (if they multiply both sides of the formula surely they do nothing? wait, no, distance is unscaled so higher theta reduces the influence of distance compared to weight when packing)
    t, p, v = best_packing(inst, best_tour, thetas=(0.5, 1.0, 2.0, 4.0))
    if v > best_val:
        best_tour, best_picked, best_val = t, p, v
    best_picked, best_val = bitflip(inst, best_tour, best_picked.copy(), best_val, deadline)
    print(f"final: {best_val:.1f}  ({it} iterations, {time.time() - start:.0f}s)")
    print("written to", write_solution(inst, best_tour, best_picked, algname, start))
    return best_tour, best_picked, best_val


def solve_MA(path, time_limit=600, seed=0, algname="MATTP"):
    """Solves a TTP instance using a Memetic Algorithm and local search.
    """
    start = time.time()
    deadline = start + time_limit - 15
    random.seed(seed)
    np.random.seed(seed)

    inst = Instance(path)

    # attempt at the MA method
    greenttp = MA_TTP(inst, pop_size=30)
    
    it = 0
    current_gen = greenttp.generations[0]
    # iterate the MA method
    while time.time() < deadline - 0.2 * time_limit:
        it += 1
        current_gen = greenttp.solve_TTP(current_gen, offspring=180, p_localsearch=0.2, depth=500)
        print(current_gen[0]["score"][0])

    # the pruned generation from solve_TTP is sorted by the top scores by default.
    best = current_gen[0]
    best_tour = best["paths"]
    best_pack = best["packs"]
    best_score = best["score"][0]
    
    print(f"final: {best_score:.1f}  ({it} iterations, {time.time() - start:.0f}s)")
    print("written to", write_solution(inst, best_tour, best_pack, algname, start))
    return best_tour, best_pack, best_score
    

    


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("instance")
    ap.add_argument("--time", type=float, default=600, help="seconds")
    ap.add_argument("--seed", type=int, default=0)
    # args = ap.parse_args()
    # solve(args.instance, args.time, args.seed)
    # solve("src/joeblems/fnl4461_n22300_uncorr-similar-weights_05.ttp", 600, 0)

    solve_MA("src/joeblems/a280_n279_bounded-strongly-corr_01.ttp", 180, 0)

