#include "LKH.h"
#include "CLARIST.h"

/*
 * The MergeWithTourCLARIST function attempts to find a short tour by merging
 * a given tour, T1, with another tour, T2. T1 is given by the Suc pointers
 * of its nodes. T2 is given by the Next pointers of its nodes.
 *
 * Originally programmed by X. Clarist. Adapted for LKH by K. Helsgaun.
 *
 * The merging algorithm may be described as follows:
 * Let G be the graph consisting of the nodes and the union of the edges of
 * T1 and T2.
 * The algorithm first identifies the nodes of degree 2 in G.
 * It subsequently identifies the components. A component consists of
 * adjacent nodes in G that are not of degree 2.
 * This base being established, the goal is to determine if a path of T1
 * that is part of a component can be replaced by a path of T2 that is part
 * of the same component, in the case this reduces the length of T1.
 * It may happen that such a replacement does not result in a tour,
 * because sometimes two or more components are related to each other,
 * and the replacement will only result in a tour if those components are
 * replaced all at once. Therefore, the algorithm tries to find the
 * neighboring components in order to fuse them.
 * The following process is applied to determine if two components C1 and C2
 * may be fused:
 * Departing from node N of C1, let's move along the paths of T2 inside of
 * C1 and along the paths of T1 outside of C1. If N is met again, and only
 * C1 and C2 have been visited, they are fused. After a round of fusion on
 * components, the following validation process is used to determine if the
 * replacement of the paths of T1 by the paths of T2 inside of a component
 * (or a fused component) will result in a tour:
 * Let n1 be the number of accesses to the component, if the paths of T1
 * are followed inside the component and outside of it.
 * Let n2 be the number of accesses to the component, if the paths of T2
 * are followed inside the component and the paths of T1 outside of it.
 * If n1 = n2, the replacement will result in a tour.
 * Iterations of fusions and validations are performed as many times as
 * possible (the valid components are excluded after each iteration).
 * Finally, the replacement of valid components that reduce the length is
 * made in T1.
 *
 * Sometimes a shorter tour can be found by switching T1 and T2.
 * The algorithm above is therefore executed again after a switch of
 * T1 and T2, and the shortest tour found is selected.
 *
 * Changes in this version:
 *
 *  1. Penalty-aware component selection (LKH-3). When a penalty function is
 *     present, the set of components to transcribe is no longer chosen by
 *     cost alone. If transcribing all valid cost-reducing components does not
 *     increase the penalty, that set is used, as before. Otherwise a greedy
 *     search over the valid components is made (most cost-reducing first,
 *     then components that increase cost but may reduce the penalty), and a
 *     component is kept only if it improves (penalty, cost) lexicographically.
 *     The number of penalty evaluations is bounded by CLARIST_MAX_EVALS.
 *     If the parent is infeasible, the merge is attempted even when no
 *     component reduces cost.
 *
 *  2. Fallback when the full set fails valid_tour(): instead of discarding
 *     the merge, components are added greedily while the result stays a tour.
 *
 *  3. Clean final selection among T1, T1' (T1 merged) and T2' (T2 merged),
 *     using lexicographic (penalty, cost) comparison. Fixes:
 *       - T2' was rejected when it was better than T1' in penalty but no
 *         better than T2 in penalty (e.g., both T2 and T2' feasible while
 *         T1' infeasible).
 *       (The original rule that, with equal penalties, rejects a T1' whose
 *         cost equals that of T2 is kept, so plain TSP runs are unchanged.)
 *       - RouteNodes, RouteScore and RouteCost were left holding the values
 *         for T2' when T1' was selected.
 *
 *     For problems with a penalty function the selection is chosen at run
 *     time by the parameter
 *       RECOMBINATION = CLARIST [ PENALTY | COST ]
 *     PENALTY (default) is the selection described here; COST is the
 *     original selection (all valid cost-reducing components, cost only),
 *     still with the other changes below. For problems without a penalty
 *     function, the second keyword is ignored; the greedy fallback (2) and
 *     the refinement (5) are always used.
 *     Penalty evaluations during the selection use the early termination
 *     of the Penalty_* functions (bounded by the best penalty so far).
 *
 *  4. Robustness:
 *       - If T1 and T2 share no edge, T1 is returned unchanged (the
 *         original code loops forever in that case).
 *       - All work arrays are sized by Dim (DimensionSaved when solving
 *         subproblems), not by the Dimension of the first call.
 *       - find_component_extent is iterative (the recursive version can
 *         overflow the stack on large instances with large components).
 *       - validate_components no longer mallocs/frees on every call.
 *       - difact[-1] is initialized.
 *
 *  5. Refined selection, problems without a penalty function: the
 *     selection (all valid cost-reducing components, or the greedy
 *     fallback) is improved by flipping single components and, within
 *     each fused group, by an exhaustive search over its components (up
 *     to REFINE_EXACT_SIZE) or pair flips. A change is kept if the result
 *     is shorter and still a tour (at most REFINE_MAX_EVALS valid_tour
 *     checks per merge). A merge is never worse than without the
 *     refinement.
 */

#ifndef CLARIST_MAX_EVALS
#define CLARIST_MAX_EVALS 50
#endif

typedef struct RouteInfo {
    GainType Nodes, Score, Cost;
} RouteInfo;

static int AllocDim = 0;
static rec **Stack;            /* For find_component_extent */
static rec **ptoutBuf;         /* For validate_components */
static int *enterCnt;          /* For validate_components */
static int *GroupList;         /* For penalty-aware selection */
static int *Chosen;            /* For penalty-aware selection */
static GainType BasePenalty;   /* Penalty of the tour being merged into */
static int *RefRoot, *RefHead, *RefNext, *RefMem;   /* For RefineSelection */

/*
 * SaveRoute and RestoreRoute save and restore the route statistics
 * (RouteNodes, RouteScore and RouteCost) computed by the penalty function
 * for the tour last evaluated.
 */

static void SaveRoute(RouteInfo * R)
{
    R->Nodes = RouteNodes;
    R->Score = RouteScore;
    R->Cost = RouteCost;
}

static void RestoreRoute(RouteInfo * R)
{
    RouteNodes = R->Nodes;
    RouteScore = R->Score;
    RouteCost = R->Cost;
}

/*
 * The Better function returns 1 if (P1, C1) is lexicographically smaller
 * than (P2, C2), that is, if the penalty P1 is smaller than P2, or the
 * penalties are equal and the cost C1 is smaller than C2.
 */

static int Better(GainType P1, GainType C1, GainType P2, GainType C2)
{
    return P1 < P2 || (P1 == P2 && C1 < C2);
}

/* Build the Suc/Pred pointers from the ptbufN/ptbufP links */
static void BuildSucFromBuf(void)
{
    Node *N = FirstNode, *Prev = NULL;
    rec *ptcur;

    do {
        ptcur = &vecpttra[N->Id];
        N->Suc = &NodeSet[ptcur->ptbufN->ID] != Prev ?
            &NodeSet[ptcur->ptbufN->ID] : &NodeSet[ptcur->ptbufP->ID];
        N->Suc->Pred = Prev = N;
    } while ((N = N->Suc) != FirstNode);
}

/*
 * The EvalPenalty function returns the penalty of the tour given by the
 * Suc pointers (without early termination).
 */

static GainType EvalPenalty(void)
{
    CurrentPenalty = PLUS_INFINITY;
    return Penalty();
}

/*
 * Evaluate the penalty, allowing the penalty function to stop early as soon
 * as the penalty is known to exceed Bound (the Penalty_* functions stop when
 * P > CurrentPenalty, or P == CurrentPenalty and CurrentGain <= 0).
 * With CurrentGain = 1, a result > Bound means "worse than Bound";
 * a result <= Bound is exact. Route globals may be partial afterwards.
 */
static GainType EvalPenaltyBound(GainType Bound)
{
    GainType SavedGain = CurrentGain, P;

    CurrentGain = 1;
    CurrentPenalty = Bound;
    P = Penalty();
    CurrentGain = SavedGain;
    return P;
}

/* Reset the offspring links to the current base tour (ptN/ptP) */
static void ResetOffspring(void)
{
    rec *ptcur = ptdeb;

    do {
        ptcur->ptbufN = ptcur->ptN;
        ptcur->ptbufP = ptcur->ptP;
    } while ((ptcur = ptcur->ptN) != ptdeb);
}

/*
 * The SetGroupActive function selects (Value = 1) or deselects (Value = 0)
 * all components of group g (difact).
 */

static void SetGroupActive(int g, int Value)
{
    int i;

    for (i = 1; i <= difnbr; i++)
        if (grp2[i] == g)
            difact[i] = Value;
}

/*
 * The Allocate function allocates the work arrays, sized by the dimension
 * (DimensionSaved when subproblems are solved). They are reallocated only
 * if a larger dimension is needed.
 */

static void Allocate(void)
{
    int Dim = SubproblemSize == 0 ? Dimension : DimensionSaved, i;

    if (vecpttra != NULL && Dim <= AllocDim)
        return;
    if (vecpttra != NULL) {
        free(vecpttra);
        free(lnkdif);
        free(lnkgrp);
        free(grp2);
        free(grp2N);
        free(difact - 1);
        free(diftst1);
        free(diftst2);
        free(Stack);
        free(ptoutBuf);
        free(enterCnt);
        free(GroupList);
        free(Chosen);
        free(RefRoot);
        free(RefHead);
        free(RefNext);
        free(RefMem);
    }
    AllocDim = Dim;
    vecpttra = (rec *) calloc(Dim + 1, sizeof(rec));
    for (i = 1; i <= Dim; i++)
        vecpttra[i].ID = i;
    lnkdif = (double *) malloc((Dim + 1) * sizeof(double));
    lnkgrp = (double *) malloc((Dim + 1) * sizeof(double));
    grp2 = (int *) malloc((Dim + 1) * sizeof(int));
    grp2N = (int *) malloc((Dim + 1) * sizeof(int));
    difact = (int *) calloc(Dim + 2, sizeof(int));
    difact++;
    diftst1 = (int *) malloc((Dim + 1) * sizeof(int));
    diftst2 = (int *) malloc((Dim + 1) * sizeof(int));
    Stack = (rec **) malloc((Dim + 1) * sizeof(rec *));
    ptoutBuf = (rec **) malloc((Dim + 1) * sizeof(rec *));
    enterCnt = (int *) malloc((Dim + 1) * sizeof(int));
    GroupList = (int *) malloc((Dim + 1) * sizeof(int));
    Chosen = (int *) malloc((Dim + 1) * sizeof(int));
    RefRoot = (int *) malloc((Dim + 1) * sizeof(int));
    RefHead = (int *) malloc((Dim + 1) * sizeof(int));
    RefNext = (int *) malloc((Dim + 1) * sizeof(int));
    RefMem = (int *) malloc((Dim + 1) * sizeof(int));
}

GainType MergeWithTourCLARIST(void)
{
    Node *N;
    rec *ptcur;
    double len;
    int Choice;
    GainType Cost1 = 0, Cost2 = 0, OldCost1, OldCost2, BestCost, BestPenalty;
    GainType Penalty1 = 0, Penalty2 = 0, NewPenalty1 = 0, NewPenalty2 = 0;
    RouteInfo R1 = {0, 0, 0}, RT1 = {0, 0, 0}, RT2 = {0, 0, 0};

    Allocate();
    N = FirstNode;
    ptdeb = &vecpttra[N->Id];
    do {
        ptcur = &vecpttra[N->Id];
        (ptcur->ptN = ptcur->ptbufN = &vecpttra[N->Suc->Id])->ptP = ptcur;
        (ptcur->pt2N = &vecpttra[N->Next->Id])->pt2P = ptcur;
        ptcur->ptbufN->ptbufP = ptcur;
        N->Next->Prev = N->Suc->Pred = N;
        N->SucSaved = N->Suc;
        ptcur->len = (C(N, N->Suc) - N->Pi - N->Suc->Pi) / Precision;
        ptcur->len2 = (C(N, N->Next) - N->Pi - N->Next->Pi) / Precision;
        Cost1 += ptcur->len;
        Cost2 += ptcur->len2;
    } while ((N = N->Suc) != FirstNode);
    if (Penalty) {
        Penalty1 = EvalPenalty();
        SaveRoute(&R1);
    }
    if (Cost1 == Cost2) {
        N = FirstNode;
        do {
            if (N->Suc != N->Next && N->Suc != N->Prev)
                break;
        } while ((N = N->Suc) != FirstNode);
        if (N == FirstNode &&
            (N->Suc == N->Next || N->Suc == N->Prev)) {
            CurrentPenalty = Penalty1;
            if (Penalty)
                RestoreRoute(&R1);
            return Cost1;
        }
    }
    /* The component analysis needs at least one edge common to T1 and T2
       (it loops forever otherwise). With the 2-node transformation the
       fixed edges are always common, but two tours of a symmetric instance
       (e.g., a trial tour and the ordinal tour) may share no edge.
       Then T1 is kept unchanged. */
    N = FirstNode;
    do {
        if (N->Suc == N->Next || N->Suc == N->Prev)
            break;
    } while ((N = N->Suc) != FirstNode);
    if (N->Suc != N->Next && N->Suc != N->Prev) {
        CurrentPenalty = Penalty1;
        if (Penalty)
            RestoreRoute(&R1);
        return Cost1;
    }
    OldCost1 = Cost1;
    OldCost2 = Cost2;

    if (Penalty) {
        N = FirstNode;
        do
            (N->Suc = N->Next)->Pred = N;
        while ((N = N->Suc) != FirstNode);
        Penalty2 = EvalPenalty();
        do
            (N->Suc = N->SucSaved)->Pred = N;
        while ((N = N->Suc) != FirstNode);
    }

    /* T1' = T1 merged with T2 */
    BasePenalty = Penalty1;
    Cost1 += merge_clarist();
    BuildSucFromBuf();
    if (Penalty) {
        NewPenalty1 = EvalPenalty();
        SaveRoute(&RT1);
    }
    N = FirstNode;
    do {
        ptcur = &vecpttra[N->Id];
        ptcur->ptbufPsaved = ptcur->ptbufP;
        ptcur->ptbufNsaved = ptcur->ptbufN;
    } while ((N = N->Suc) != FirstNode);

    /* Swap the roles of T1 and T2 */
    do {
        rec *pt;
        ptcur = &vecpttra[N->Id];
        pt = ptcur->pt2N;
        (ptcur->pt2N = ptcur->ptN)->pt2P = ptcur;
        (ptcur->ptN = ptcur->ptbufN = pt)->ptP = ptcur;
        ptcur->ptbufN->ptbufP = ptcur;
        len = ptcur->len;
        ptcur->len = ptcur->len2;
        ptcur->len2 = len;
    } while ((N = N->Suc) != FirstNode);

    /* T2' = T2 merged with T1 */
    BasePenalty = Penalty2;
    Cost2 += merge_clarist();
    BuildSucFromBuf();
    if (Penalty) {
        NewPenalty2 = EvalPenalty();
        SaveRoute(&RT2);
    }

    /* Select the best of T1, T1' and T2' (T2' only if it improves T2) */
    Choice = 0;
    BestPenalty = Penalty1;
    BestCost = OldCost1;
    /* As in the original: with equal penalties, a T1' whose cost equals
       that of T2 is not accepted (it is most likely a copy of T2) */
    if (!(NewPenalty1 == Penalty1 && Cost1 == OldCost2) &&
        Better(NewPenalty1, Cost1, BestPenalty, BestCost)) {
        Choice = 1;
        BestPenalty = NewPenalty1;
        BestCost = Cost1;
    }
    if (Better(NewPenalty2, Cost2, Penalty2, OldCost2) &&
        Better(NewPenalty2, Cost2, BestPenalty, BestCost)) {
        Choice = 2;
        BestPenalty = NewPenalty2;
        BestCost = Cost2;
    }

    if (Choice == 0) {
        N = FirstNode;
        do
            (N->Suc = N->SucSaved)->Pred = N;
        while ((N = N->Suc) != FirstNode);
        if (Penalty)
            RestoreRoute(&R1);
    } else if (Choice == 1) {
        Node *Prev = NULL;
        N = FirstNode;
        do {
            ptcur = &vecpttra[N->Id];
            N->Suc = &NodeSet[ptcur->ptbufNsaved->ID] != Prev ?
                &NodeSet[ptcur->ptbufNsaved->ID] :
                &NodeSet[ptcur->ptbufPsaved->ID];
            N->Suc->Pred = Prev = N;
        } while ((N = N->Suc) != FirstNode);
        if (Penalty)
            RestoreRoute(&RT1);
    } else if (Penalty)
        RestoreRoute(&RT2);
    CurrentPenalty = BestPenalty;

    Hash = 0;
    N = FirstNode;
    do
        Hash ^= Rand[N->Id] * Rand[N->Suc->Id];
    while ((N = N->Suc) != FirstNode);
    if (TraceLevel >= 2 && Choice != 0 &&
        Better(BestPenalty, BestCost, Penalty2, OldCost2)) {
        printff("CLARIST: ");
        if (Penalty)
            printff(GainFormat "_",
                    (ProblemType == MSCTSP ? -1 : 1) * CurrentPenalty);
        printff(GainFormat "\n",
                (ProblemType == MSCTSP ? -1 : 1) * BestCost);
    }
    return BestCost;
}

/*
 * Greedy selection of components when the full set of cost-reducing
 * components is not a tour, or (with a penalty function) increases the
 * penalty. On return, difact holds the chosen set; the function returns
 * its total cost change. Requires ptdebcom2 to be unchanged by callers
 * of valid_tour/generate_offspring between evaluations.
 */
static GainType GreedySelect(rec * Start)
{
    int ng = 0, i, j, g, Evals = 0;
    GainType BestGain = 0, BestP = BasePenalty, Gain, P;

    for (i = 1; i <= difnbr; i++) {
        difact[i] = 0;
        if (grp2[i] == i && diftst1[i]) {
            if (lnkgrp[i] < 0 || Penalty)
                GroupList[ng++] = i;
        }
    }
    /* Insertion sort on gain (most negative first); ng is usually small */
    for (i = 1; i < ng; i++) {
        g = GroupList[i];
        for (j = i - 1; j >= 0 && lnkgrp[GroupList[j]] > lnkgrp[g]; j--)
            GroupList[j + 1] = GroupList[j];
        GroupList[j + 1] = g;
    }
    for (i = 0; i < ng; i++)
        Chosen[i] = 0;
    for (i = 0; i < ng; i++) {
        g = GroupList[i];
        Gain = BestGain + (GainType) lnkgrp[g];
        if (!Penalty && Gain >= BestGain)
            break;
        SetGroupActive(g, 1);
        ptdebcom2 = Start;
        if (!valid_tour()) {
            SetGroupActive(g, 0);
            continue;
        }
        if (Penalty) {
            if (Evals++ >= CLARIST_MAX_EVALS) {
                SetGroupActive(g, 0);
                break;
            }
            ResetOffspring();
            ptdebcom2 = Start;
            generate_offspring();
            BuildSucFromBuf();
            P = EvalPenaltyBound(BestP);
            if (!Better(P, Gain, BestP, BestGain)) {
                SetGroupActive(g, 0);
                continue;
            }
            BestP = P;
        }
        BestGain = Gain;
        Chosen[i] = 1;
    }
    for (i = 1; i <= difnbr; i++)
        difact[i] = 0;
    for (i = 0; i < ng; i++)
        if (Chosen[i])
            SetGroupActive(GroupList[i], 1);
    return BestGain;
}

/*
 * RefineSelection improves the selection given by difact (a valid tour
 * with gain Gain) and returns the new gain. Used only without a penalty
 * function.
 */

#define REFINE_MAX_EVALS 50000
#define REFINE_EXACT_SIZE 12

static long RefineEvals;

/*
 * The ValidSel function returns 1 if the current selection of components
 * (difact) gives a tour, counting the number of such tests.
 */

static int ValidSel(rec * Start)
{
    ptdebcom2 = Start;
    RefineEvals++;
    return valid_tour();
}

static GainType RefineSelection(rec * Start, GainType Gain)
{
    int i, j, k, a, b, n = difnbr, Improved;
    int *Root = RefRoot, *Head = RefHead, *NextM = RefNext, *Mem = RefMem;
    double G = (double) Gain, d, Best;

    RefineEvals = 0;
    for (i = 0; i <= n; i++)
        Head[i] = -1;
    for (i = n; i >= 1; i--) {
        Root[i] = grp2[i];
        NextM[i] = Head[Root[i]];
        Head[Root[i]] = i;
    }
    do {
        Improved = 0;
        for (i = 1; i <= n && RefineEvals < REFINE_MAX_EVALS; i++) {
            d = difact[i] ? -lnkdif[i] : lnkdif[i];
            if (d >= 0)
                continue;
            difact[i] ^= 1;
            if (ValidSel(Start)) {
                G += d;
                Improved = 1;
            } else
                difact[i] ^= 1;
        }
        for (i = 1; i <= n && RefineEvals < REFINE_MAX_EVALS; i++) {
            if (Root[i] != i)
                continue;
            k = 0;
            for (j = Head[i]; j != -1; j = NextM[j])
                Mem[k++] = j;
            if (k < 2)
                continue;
            if (k <= REFINE_EXACT_SIZE) {
                int Mask, BestMask = -1, Cur = 0;
                for (a = 0; a < k; a++)
                    if (difact[Mem[a]])
                        Cur |= 1 << a;
                Best = 0;
                for (Mask = 0; Mask < (1 << k); Mask++) {
                    if (Mask == Cur)
                        continue;
                    d = 0;
                    for (a = 0; a < k; a++)
                        if (((Mask >> a) & 1) != ((Cur >> a) & 1))
                            d += (Mask >> a) & 1 ? lnkdif[Mem[a]] :
                                -lnkdif[Mem[a]];
                    if (d >= Best)
                        continue;
                    for (a = 0; a < k; a++)
                        difact[Mem[a]] = (Mask >> a) & 1;
                    if (ValidSel(Start)) {
                        Best = d;
                        BestMask = Mask;
                    }
                }
                if (BestMask < 0)
                    BestMask = Cur;
                for (a = 0; a < k; a++)
                    difact[Mem[a]] = (BestMask >> a) & 1;
                if (Best < 0) {
                    G += Best;
                    Improved = 1;
                }
            } else {
                for (a = 0; a < k && RefineEvals < REFINE_MAX_EVALS; a++)
                    for (b = a + 1;
                         b < k && RefineEvals < REFINE_MAX_EVALS; b++) {
                        double da = difact[Mem[a]] ? -lnkdif[Mem[a]] :
                            lnkdif[Mem[a]];
                        double db = difact[Mem[b]] ? -lnkdif[Mem[b]] :
                            lnkdif[Mem[b]];
                        if (da + db >= 0)
                            continue;
                        difact[Mem[a]] ^= 1;
                        difact[Mem[b]] ^= 1;
                        if (ValidSel(Start)) {
                            G += da + db;
                            Improved = 1;
                        } else {
                            difact[Mem[a]] ^= 1;
                            difact[Mem[b]] ^= 1;
                        }
                    }
            }
        }
    } while (Improved && RefineEvals < REFINE_MAX_EVALS);
    ptdebcom2 = Start;
    return (GainType) G;
}

/*
 * The merge_clarist function merges T2 into T1 (in one direction) and
 * returns the change of the cost (negative, or 0 if no improvement was
 * found). The new tour, the offspring, is given by the ptbufP and ptbufN
 * pointers of the records. The steps are:
 *
 *   1. reduce_path_tour1: the paths common to T1 and T2 are contracted.
 *   2. tag_all_components: the components are numbered, the difference of
 *      length of T2 and T1 inside each component is computed (lnkdif), and
 *      the reduced tour is built (T1 seen as a cycle of traversals of
 *      components, connected by common paths).
 *   3. reduce_path_tour2: the traversals of the components along T2.
 *   4. Fusion (fuse_components) and validation (validate_components) of the
 *      components, repeated as long as components are fused.
 *   5. Selection of the valid components to be replaced, and generation of
 *      the offspring (generate_offspring).
 */

int merge_clarist(void)
{
    rec *ptcur, *Start;
    int i, j;
    GainType Gain;

    /* Contract the common paths and number the components */
    reduce_path_tour1();
    tag_all_components();
    if (difnegfnd ||
        (Penalty && PenaltyAwareRecombination && BasePenalty > 0)) {
        reduce_path_tour2();
        /* Each component is a group of its own */
        for (i = 0; i <= difnbr; i++) {
            grp2[i] = i;
            grp2N[i] = i;
            diftst1[i] = 0;
            lnkgrp[i] = lnkdif[i];
            difact[i] = 0;
        }
        /* Fusions and validations are repeated as long as components are
           fused, until all groups are valid. After each round, the
           traversals of valid groups, and of components where T1 and T2
           are the same (pt21 == pt22), are removed from the reduced tour
           (the ptCC links bypass them) */
        j = 0;
        do {
            fusgrp2 = 0;
            j++;
            ptdebtog = ptdebcom2;
            fuse_components();
            if (j == 1 || fusgrp2)
                validate_components();
            stop = 1;
            if (fusgrp2) {
                for (i = 1; i <= difnbr; i++) {
                    if (!diftst1[grp2[i]]) {
                        stop = 0;
                        break;
                    }
                }
            }
            if (!stop) {
                ptcur = ptdebcom2;
                do
                    ptcur = ptcur->pt21->ptCC;
                while ((ptcur->pt21 == ptcur->pt22 ||
                        diftst1[grp2[ptcur->diftag]]) &&
                       ptcur != ptdebcom2);
                ptdebcom2 = ptcur;
                if (ptcur->pt21 != ptcur->pt22 &&
                    !diftst1[grp2[ptcur->diftag]]) {
                    do {
                        if (ptcur->pt21 == ptcur->pt22 ||
                            diftst1[grp2[ptcur->diftag]]) {
                            pttmp = ptcur->pt21->ptCC;
                            ptcur->ptCC->ptCC = pttmp;
                            pttmp->ptCC = ptcur->ptCC;
                            ptcur = pttmp;
                        } else
                            ptcur = ptcur->pt21->ptCC;
                    } while (ptcur != ptdebcom2);
                }
            }
        } while (!stop);
        Start = ptdebcom2;

        /* First try: all valid cost-reducing components (as before) */
        totdif = 0;
        for (i = 1; i <= difnbr; i++) {
            if (diftst1[grp2[i]] && lnkgrp[grp2[i]] < 0) {
                difact[i] = 1;
                totdif += lnkdif[i];
            }
        }
        if (Penalty && !PenaltyAwareRecombination) {
            /* Original selection: all valid cost-reducing components */
            if (totdif < 0 && valid_tour()) {
                generate_offspring();
                return (int) totdif;
            }
            return 0;
        }
        if (totdif < 0 && valid_tour()) {
            if (!Penalty)
                totdif = RefineSelection(Start, (GainType) totdif);
            ptdebcom2 = Start;
            generate_offspring();
            if (!Penalty)
                return (int) totdif;
            BuildSucFromBuf();
            if (EvalPenaltyBound(BasePenalty) <= BasePenalty)
                return (int) totdif;
        }

        /* Fallback: greedy, penalty-aware selection */
        Gain = GreedySelect(Start);
        if (!Penalty)
            Gain = RefineSelection(Start, Gain);
        ResetOffspring();
        if (Gain != 0 || Penalty) {
            int Any = 0;
            for (i = 1; i <= difnbr; i++)
                Any |= difact[i];
            if (Any) {
                ptdebcom2 = Start;
                generate_offspring();
                return (int) Gain;
            }
        }
        return 0;
    }
    return 0;
}

/*
 * The reduce_path_tour1 function contracts the paths common to T1 and T2
 * (maximal paths of T1 whose edges are also edges of T2). Following T1:
 *
 *   - The inner nodes of a common path (both of their T1 edges are common,
 *     so they have degree 2 in the union graph of T1 and T2) get
 *     diftag = -1.
 *   - The two end nodes of a common path point to each other (ptC).
 *   - The first node of each common path points to the first node of the
 *     preceding common path (pt1C).
 *   - The nodes between two common paths get ptC = NULL.
 *
 * On return, ptdebcom is the first node of a common path.
 */

void reduce_path_tour1(void)
{
    rec *ptcur, *ptcom;

    ptcur = ptdeb;
    if (ptcur->pt2N != ptcur->ptN && ptcur->pt2P != ptcur->ptN) {
        do
            ptcur = ptcur->ptN;
        while (ptcur->pt2N != ptcur->ptN && ptcur->pt2P != ptcur->ptN);
    } else {
        while (ptcur->pt2N == ptcur->ptP || ptcur->pt2P == ptcur->ptP)
            ptcur = ptcur->ptP;
    }
    ptdebcom = ptcur;
    do {
        ptcom = ptcur;
        ptcur = ptcur->ptN;
        while (ptcur->pt2N == ptcur->ptN || ptcur->pt2P == ptcur->ptN) {
            ptcur->diftag = -1;
            ptcur = ptcur->ptN;
        }
        ptcur->ptC = ptcom;
        ptcom->ptC = ptcur;
        ptcur->diftag = 0;
        ptcur = ptcur->ptN;
        while (ptcur->pt2N != ptcur->ptN && ptcur->pt2P != ptcur->ptN) {
            ptcur->ptC = NULL;
            ptcur->diftag = 0;
            ptcur = ptcur->ptN;
        }
        ptcur->diftag = 0;
        ptcur->pt1C = ptcom;
    } while (ptcur != ptdebcom);
}

/*
 * The find_component_extent function tags all nodes of the component that
 * contains ptstart with the number difcnt (diftag), by a depth-first
 * search over the T1 and T2 edges. The search does not enter the inner
 * nodes of common paths (diftag = -1). lnkcnt1 and lnkcnt2 accumulate the
 * lengths of the T1 and T2 edges of the component (each edge is counted
 * from both of its end nodes).
 *
 * The search is iterative (the recursive version may overflow the stack
 * on large instances).
 */

void find_component_extent(rec * ptstart)
{
    int top = 0;
    rec *ptcur, *nb[4];
    int k;

    ptstart->diftag = difcnt;
    Stack[top++] = ptstart;
    while (top > 0) {
        ptcur = Stack[--top];
        if (ptcur->ptP->diftag != -1)
            lnkcnt1 += ptcur->ptP->len;
        if (ptcur->ptN->diftag != -1)
            lnkcnt1 += ptcur->len;
        if (ptcur->pt2P->diftag != -1)
            lnkcnt2 += ptcur->pt2P->len2;
        if (ptcur->pt2N->diftag != -1)
            lnkcnt2 += ptcur->len2;
        nb[0] = ptcur->ptP;
        nb[1] = ptcur->ptN;
        nb[2] = ptcur->pt2P;
        nb[3] = ptcur->pt2N;
        for (k = 0; k < 4; k++) {
            if (nb[k]->diftag == 0) {
                nb[k]->diftag = difcnt;
                Stack[top++] = nb[k];
            }
        }
    }
}

/*
 * The tag_one_component function tags the component that contains ptcur
 * with the next component number, difcnt, and computes lnkdif[difcnt],
 * the length of its T2 edges minus the length of its T1 edges (negative if
 * T2 is shorter inside the component). difnegfnd is set to 1 if a
 * component is shorter in T2.
 */

void tag_one_component(rec * ptcur)
{
    lnkcnt1 = 0;
    lnkcnt2 = 0;
    find_component_extent(ptcur);
    lnkdif[difcnt] = (lnkcnt2 - lnkcnt1) * 0.5;
    if (lnkdif[difcnt] < 0)
        difnegfnd = 1;
    difcnt++;
}

/*
 * The tag_all_components function numbers all components (diftag, with
 * difnbr components in all) and builds the reduced tour: T1 seen as a
 * cycle of traversals of components, where consecutive traversals are
 * connected by a common path. For each traversal, pt21 links the node
 * where T1 enters the component to the node where T1 leaves it, and ptCC
 * links the two end nodes of each common path between two traversals.
 * totC21 is the number of traversals, and ptdebcom2 is the start of the
 * reduced tour.
 */

void tag_all_components(void)
{
    rec *ptcur, *ptcom, *pt;
    long long diftag;

    difcnt = 1;
    difnegfnd = 0;
    ptcur = ptdebcom;
    tag_one_component(ptcur);
    do
        ptcur = ptcur->pt1C;
    while (ptcur->diftag != 0 && ptcur != ptdebcom);
    totC21 = 0;
    ptdebcom2 = ptcur;

    if (ptcur->diftag == 0) {
        do {
            if (ptcur->diftag == 0)
                tag_one_component(ptcur);
            ptcom = ptcur;
            diftag = ptcom->diftag;
            do
                ptcur = ptcur->pt1C;
            while (ptcur->diftag == diftag);
            totC21++;
            pt = ptcur->ptC;
            pt->pt21 = ptcom;
            ptcom->pt21 = pt;
            ptcur->ptCC = pt;
            pt->ptCC = ptcur;
        } while (ptcur != ptdebcom2);
    } else {
        totC21++;
        pt = ptdebcom->ptC;
        pt->pt21 = ptdebcom;
        ptdebcom->pt21 = pt;
        ptdebcom->ptCC = pt;
        pt->ptCC = ptdebcom;
    }
    difnbr = difcnt - 1;
}

/*
 * The reduce_path_tour2 function determines, for each traversal of a
 * component, where T2 leaves the component when it is entered at the
 * entry node of the traversal: T2 is followed inside the component (the
 * common paths inside the component are crossed using ptC) until it
 * leaves the component. The entry node and that exit node are linked by
 * pt22.
 */

void reduce_path_tour2(void)
{
    rec *ptcur, *ptcom, *pt;
    long long diftag;

    ptcur = ptdebcom2;
    if (ptcur->ptN == ptcur->pt2N || ptcur->ptP == ptcur->pt2N)
        ptcur = ptcur->ptC;
    ptdebcom2 = ptcur;
    do {
        ptcom = ptcur;
        diftag = ptcom->diftag;
        do {
            do
                ptcur = ptcur->pt2N;
            while (ptcur->ptC == NULL);
            ptcur = ptcur->ptC;
        } while (ptcur->diftag == diftag && ptcur != ptdebcom2);
        pt = ptcur->ptC;
        pt->pt22 = ptcom;
        ptcom->pt22 = pt;
    } while (ptcur != ptdebcom2);
}

/*
 * The fuse_components function fuses groups of components (grp2 gives the
 * group of each component; grp2N links the components of a group in a
 * circular list). Starting at an entry node of group C1, the reduced tour
 * is followed along T2 inside C1 (pt22) and along T1 outside of C1 (pt21),
 * crossing the common paths (ptCC). If the start is reached again and
 * exactly one other group, C2, has been visited, C1 and C2 are fused (and
 * their gains, lnkgrp, are added). fusgrp2 is set to 1 if a fusion was
 * made.
 */

void fuse_components(void)
{
    rec *ptcur, *ptcom, *ptcom1;
    int diftag, idxdif, grp2idxdif;
    int unique;

    ptcom = ptcom1 = ptdebtog;
    do {
        idxdif = ptcom1->diftag;
        grp2idxdif = grp2[idxdif];
        ptcur = ptcom1->pt22->ptCC;
        diftag = 0;
        unique = 0;
        do {
            if (grp2[ptcur->diftag] != grp2idxdif) {
                if (grp2[ptcur->diftag] != grp2[diftag]) {
                    if (diftag == 0) {
                        diftag = ptcur->diftag;
                        unique = 1;
                    } else
                        unique = 0;
                }
                ptcur = ptcur->pt21->ptCC;
            } else
                ptcur = ptcur->pt22->ptCC;
        } while ((unique || diftag == 0) && ptcur != ptcom1);
        if (unique && diftag != 0) {
            fusgrp2 = 1;
            lnkgrp[grp2idxdif] += lnkgrp[grp2[diftag]];
            idx2 = diftag;
            grp2[idx2] = grp2idxdif;
            while (grp2N[idx2] != diftag) {
                idx2 = grp2N[idx2];
                grp2[idx2] = grp2idxdif;
            }
            grp2N[idx2] = grp2N[idxdif];
            grp2N[idxdif] = diftag;
        }
        do
            ptcom1 = ptcom1->pt21->ptCC;
        while (grp2[ptcom1->diftag] == grp2idxdif && ptcom1 != ptcom);
    } while (ptcom1 != ptcom);
}

/*
 * The validate_components function determines which groups are valid,
 * that is, groups where replacing the T1 paths by the T2 paths gives a
 * tour (diftst1). For each group:
 *
 *   n1 = the number of times the reduced tour enters the group (enterCnt).
 *   n2 = the number of entries met when the tour is followed along T2
 *        inside the group (pt22) and along T1 outside of it (ptE links the
 *        exit of one traversal of the group to the entry of the next
 *        traversal of the same group).
 *
 * The group is valid if n1 = n2.
 */

void validate_components(void)
{
    rec *ptcom, *ptcur, *pt;
    rec **ptout = ptoutBuf;
    long long grp2diftag;
    int cnt, i;

    ptcur = ptdebcom2;
    do {
        ptcur->ptE = NULL;
        ptcur = ptcur->pt21;
        ptcur->ptE = NULL;
        ptcur = ptcur->ptCC;
    } while (ptcur != ptdebcom2);

    for (i = 1; i <= difnbr; i++) {
        ptout[i] = NULL;
        enterCnt[i] = 0;
        diftst2[i] = 0;
    }
    ptcur = ptdebcom2;
    for (i = 1; i <= 2; i++) {
        do {
            grp2diftag = grp2[ptcur->diftag];
            pt = ptout[grp2diftag];
            if (pt != NULL) {
                ptcur->ptE = pt;
                pt->ptE = ptcur;
            }
            if (i == 2)
                enterCnt[grp2diftag]++;
            ptcur = ptcur->pt21;
            ptout[grp2[ptcur->diftag]] = ptcur;
            ptcur = ptcur->ptCC;
        } while (ptcur != ptdebcom2);
    }
    ptcom = ptdebcom2;
    do {
        if (diftst2[grp2[ptcom->diftag]] == 0) {
            cnt = 0;
            ptcur = ptcom;
            do {
                cnt++;
                ptcur = ptcur->pt22->ptE;
            } while (ptcur != ptcom);
            grp2diftag = grp2[ptcom->diftag];
            diftst2[grp2diftag] = 1;
            if (cnt == enterCnt[grp2diftag])
                diftst1[grp2diftag] = 1;
        }
        ptcom = ptcom->pt21->ptCC;
    } while (ptcom != ptdebcom2);
}

/*
 * The valid_tour function returns 1 if the selection of components given
 * by difact gives a tour. The reduced tour is followed from ptdebcom2:
 * through a selected component along T2 (pt22), through other components
 * along T1 (pt21), and to the next component through a common path (ptC).
 * The selection gives a tour if all totC21 traversals are visited before
 * the start is reached again.
 */

int valid_tour(void)
{
    rec *ptcur;

    cntC2 = 0;
    ptcur = ptdebcom2;
    do {
        if (!difact[ptcur->diftag])
            ptcur = ptcur->pt21->ptC;
        else
            ptcur = ptcur->pt22->ptC;
        cntC2++;
    } while (ptcur != ptdebcom2);
    return cntC2 == totC21;
}

/*
 * The generate_offspring function makes the offspring from T1 and the
 * selection of components given by difact: for each selected component,
 * the nodes on the T1 paths through the component get their T2 neighbors
 * as offspring neighbors (ptbufP and ptbufN).
 */

void generate_offspring(void)
{
    rec *ptcur, *ptlas, *ptlas2, *pt1C;

    if (ptdebcom2->ptP == ptdebcom2->pt2P ||
        ptdebcom2->ptP == ptdebcom2->pt2N)
        ptdebcom2 = ptdebcom2->ptC;
    ptcur = ptdebcom2;
    do {
        if (difact[ptcur->diftag]) {
            ptlas2 = ptcur->pt21->ptC;
            do {
                pt1C = ptcur->pt1C;
                ptlas = pt1C->ptC->ptP;
                do {
                    ptcur->ptbufP = ptcur->pt2P;
                    ptcur->ptbufN = ptcur->pt2N;
                    ptcur = ptcur->ptP;
                } while (ptcur != ptlas);
                ptcur = pt1C;
            } while (ptcur != ptlas2);
        } else
            ptcur = ptcur->pt21->ptC;
    } while (ptcur != ptdebcom2);
}
