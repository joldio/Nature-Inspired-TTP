#include "LKH.h"

/*
 * The LearnCandidates function performs LEARNED_CANDIDATE_RUNS short
 * runs before the ordinary runs. After each of them, the edges of the
 * run's final tour are added to the candidate sets as permanent candidates
 * (Alpha = INT_MAX - 1, so that ResetCandidateSet keeps them; edges added
 * during a run by AdjustCandidateSet have Alpha = INT_MAX and are removed
 * at the end of the run).
 *
 * The final tours are used whether or not they are feasible: with
 * penalty functions, few short runs end in a feasible tour, but tours
 * with a small penalty still contain many edges of good solutions that
 * the alpha-nearness misses.
 *
 * An initial tour (INITIAL_TOUR_FILE) is ignored during the learning
 * runs: otherwise every learning run would start from it and end close to
 * it, and its edges are candidates already. The learning runs then start
 * from tours constructed as without an initial tour, which gives more
 * varied tours. The initial tour is restored before the ordinary runs.
 *
 * Each learning run uses LEARNED_CANDIDATE_TRIALS trials (if positive;
 * otherwise MAX_TRIALS).
 *
 * Default (LEARNED_CANDIDATE_RUNS not specified): for problems with a
 * penalty function, 5 learning runs of 100 trials (at most MAX_TRIALS).
 * No learning runs are made for problems without a penalty function (TSP,
 * ATSP, ...) or when an INITIAL_TOUR_FILE is given (in tests, learning
 * then gave no gain and cost 20-45% of the runs).
 *
 * The learning runs are not counted as runs and do not enter the
 * statistics; their time counts against TOTAL_TIME_LIMIT.
 */

void LearnCandidates(void)
{
    int i, Added = 0, SavedMaxTrials = MaxTrials;
    int Runs = LearnedCandidateRuns, Trials = LearnedCandidateTrials;
    GainType Cost;
    Node *N, *S, **SavedInitialSuc = 0;
    double EntryTime = GetTime();

    if (Runs < 0) {
        /* Not specified: default */
        if (!Penalty || InitialTourFileName)
            return;
        Runs = 5;
        if (Trials <= 0)
            Trials = MaxTrials < 100 ? MaxTrials : 100;
    }
    if (Runs == 0 || ProblemType == HCP || ProblemType == HPP)
        return;
    if (Trials > 0)
        MaxTrials = Trials;
    if (FirstNode->InitialSuc) {
        SavedInitialSuc = (Node **) malloc((Dimension + 1) * sizeof(Node *));
        for (i = 1; i <= Dimension; i++) {
            SavedInitialSuc[i] = NodeSet[i].InitialSuc;
            NodeSet[i].InitialSuc = 0;
        }
    }
    for (i = 1; i <= Runs; i++) {
        if (GetTime() - StartTime >= TotalTimeLimit)
            break;
        Cost = FindTour();
        N = FirstNode;
        do {
            S = N->Suc;
            if (!Fixed(N, S)) {
                int d = C(N, S);
                Added += AddCandidate(N, S, d, INT_MAX - 1);
                Added += AddCandidate(S, N, d, INT_MAX - 1);
            }
        } while ((N = S) != FirstNode);
        if (TraceLevel >= 1) {
            printff("Learning run %d: Cost = ", i);
            if (Penalty)
                printff(GainFormat "_", CurrentPenalty);
            printff(GainFormat "\n", Cost);
        }
    }
    MaxTrials = SavedMaxTrials;
    if (SavedInitialSuc) {
        for (i = 1; i <= Dimension; i++)
            NodeSet[i].InitialSuc = SavedInitialSuc[i];
        free(SavedInitialSuc);
    }
    if (TraceLevel >= 1)
        printff("Learned candidates: %d entries added, Time = %0.2f sec.\n",
                Added, fabs(GetTime() - EntryTime));
}
