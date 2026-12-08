#include "LKH.h"
#include "gpx.h"

/*
 * The MergeWithTourGPX2 function attempts to find a short tour
 * by merging a given tour, T1, with another tour, T2.
 * T1 is given by the Suc pointers of its nodes.
 * T2 is given by the Next pointers of its nodes.
 *
 * The merging algorithm uses Generalized Partition Crossover 2,
 * GPX2, described in
 *
 *      R.Tinos, D. Whitley, and G. Ochoa (2017),
 *      A new generalized partition crossover for the traveling
 *      salesman problem: tunneling between local optima.
 */

/*
 * Penalty-aware GPX2 (RECOMBINATION = GPX2 PENALTY, problems with a
 * penalty function): the choice of parent for each component is made by
 * off_gen in gpx.c using GPX2_PenaltyOfOffspring below, and the child is
 * accepted if it is lexicographically better than T1 in (penalty, cost).
 */

static Node *GPX2_First;
static Node **GPX2_Suc = 0;
static int GPX2_SucSize = 0;

/* Penalty of the full tour obtained by expanding a shrunken offspring
   (indices into Map2Node); Suc/Pred are restored afterwards */
static GainType GPX2_PenaltyOfOffspring(int *off, GainType Bound)
{
    Node *N, *NextN, *First = GPX2_First, *S;
    GainType P, SavedGain = CurrentGain;
    int i, Size = 2 * (Dimension > DimensionSaved ? Dimension :
                       DimensionSaved) + 2;

    if (Size > GPX2_SucSize) {
        free(GPX2_Suc);
        GPX2_Suc = (Node **) malloc((GPX2_SucSize = Size) * sizeof(Node *));
    }
    for (i = 0; i < n_cities; i++) {
        N = Map2Node[off[i]];
        NextN = Map2Node[off[i + 1 < n_cities ? i + 1 : 0]];
        N->OldSuc = NextN;
        NextN->OldPred = N;
    }
    N = First;
    do
        N->Mark = 0;
    while ((N = N->Suc) != First);
    N->Mark = N;
    do {
        if (!N->Suc->Mark && (!N->V || !N->Suc->V))
            S = N->Suc;
        else if (!N->Pred->Mark && (!N->V || !N->Pred->V))
            S = N->Pred;
        else if (N->OldSuc->Mark)
            S = !N->OldPred->Mark ? N->OldPred : First;
        else
            S = N->OldSuc;
        N->Mark = N;
        GPX2_Suc[N->Id] = S;
    } while ((N = S) != First);
    do {
        S = GPX2_Suc[N->Id];
        N->Suc = S;
        S->Pred = N;
    } while ((N = S) != First);
    CurrentGain = 1;
    CurrentPenalty = Bound;
    P = Penalty();
    CurrentGain = SavedGain;
    N = First;
    do
        (N->Suc = N->SucSaved)->Pred = N;
    while ((N = N->Suc) != First);
    return P;
}

GainType MergeWithTourGPX2(void)
{
    int NewDimension = 0;
    GainType Cost1 = 0, ShrunkCost1 = 0, ShrunkCost2 = 0, NewCost;
    Node *N, *First = 0, *Last;
    int *red, *blue, *offspring, i;
    GainType Penalty1 = 0, Penalty2 = 0, NewPenalty;
    int RouteNodes1 = 0;
    GainType RouteScore1 = 0;
    GainType RouteCost1 = 0;
    int PenaltyMode = Penalty && PenaltyAwareRecombination;

    if (Penalty) {
        CurrentPenalty = PLUS_INFINITY;
        Penalty1 = Penalty();
        RouteNodes1 = RouteNodes;
        RouteScore1 = RouteScore;
        RouteCost1 = RouteCost;
        N = FirstNode;
        do {
            N->OldSuc = N->Suc;
            (N->Suc = N->Next)->Pred = N;
        } while ((N = N->Suc) != FirstNode);
        CurrentPenalty = PLUS_INFINITY;
        Penalty2 = Penalty();
        do
            (N->Suc = N->OldSuc)->Pred = N;
        while ((N = N->Suc) != FirstNode);
    }
    N = FirstNode;
    do {
        N->Suc->Pred = N->Next->Prev = N;
        N->SucSaved = N->Suc;
    } while ((N = N->Suc) != FirstNode);
    i = 0;
    do {
        Cost1 += C(N, N->Suc) - N->Pi - N->Suc->Pi;
        if ((N->Suc == N->Prev || N->Suc == N->Next) &&
            (N->Pred == N->Prev || N->Pred == N->Next))
            N->V = 0;
        else {
            N->V = 1;
            NewDimension++;
            First = N;
        }
    } while ((N = N->Suc) != FirstNode);
    Cost1 /= Precision;
    if (NewDimension == 0) {
        CurrentPenalty = Penalty1;
        RouteNodes = RouteNodes1;
        RouteScore = RouteScore1;
        RouteCost = RouteCost1;
        return Cost1;
    }

    /* Shrink the tours.
       OldPred and OldSuc represent the shrunken T1.
       Prev and Next represent the shrunken T2 */
    N = First;
    Last = 0;
    do {
        if (N->V) {
            if (Last)
                (Last->OldSuc = N)->OldPred = Last;
            Last = N;
        }
    } while ((N = N->Suc) != First);
    (Last->OldSuc = First)->OldPred = Last;
    Last = 0;
    do {
        if (N->V) {
            if (Last) {
                Last->Next = N;
                if (Last != N->Prev)
                    N->Prev = Last;
            }
            Last = N;
        }
    } while ((N = N->Next) != First);
    Last->Next = First;
    if (Last != First->Prev)
        First->Prev = Last;

    n_cities = NewDimension;
    red = (int *) malloc(n_cities * sizeof(int));
    blue = (int *) malloc(n_cities * sizeof(int));
    offspring = (int *) malloc((n_cities + 1) * sizeof(int));
    Map2Node = (Node **) malloc(n_cities * sizeof(Node *));

    N = First;
    i = 0;
    do {
        Map2Node[i] = N;
        red[i] = N->Rank = i;
        i++;
        ShrunkCost1 += C(N, N->OldSuc) - N->Pi - N->OldSuc->Pi;
    } while ((N = N->OldSuc) != First);
    i = 0;
    do {
        blue[i++] = N->Rank;
        ShrunkCost2 += C(N, N->Next) - N->Pi - N->Next->Pi;
    } while ((N = N->Next) != First);
    ShrunkCost1 /= Precision;
    ShrunkCost2 /= Precision;

    /* Perform GPX2 recombination */
    if (PenaltyMode) {
        GPX2_First = First;
        gpx_penalty = GPX2_PenaltyOfOffspring;
        gpx_base_penalty = Penalty1;
    }
    NewCost = gpx(red, blue, offspring);
    gpx_penalty = 0;
    free(red);
    free(blue);
    if (PenaltyMode ? NewCost == ShrunkCost1 :
        NewCost >= ShrunkCost1 || NewCost >= ShrunkCost2) {
        free(offspring);
        free(Map2Node);
        CurrentPenalty = Penalty1;
        RouteNodes = RouteNodes1;
        RouteScore = RouteScore1;
        RouteCost = RouteCost1;
        return Cost1;
    }
    offspring[n_cities] = offspring[0];
    for (i = 0; i < n_cities; i++) {
        N = Map2Node[offspring[i]];
        Node *NextN = Map2Node[offspring[i + 1]];
        N->OldSuc = NextN;
        NextN->OldPred = N;
    }
    free(offspring);
    free(Map2Node);

    /* Expand the offspring into a full tour */
    N = FirstNode;
    do
        N->Mark = 0;
    while ((N = N->Suc) != FirstNode);
    N = First;
    N->Mark = N;
    do {
        if (!N->Suc->Mark && (!N->V || !N->Suc->V))
            N->OldSuc = N->Suc;
        else if (!N->Pred->Mark && (!N->V || !N->Pred->V))
            N->OldSuc = N->Pred;
        else if (N->OldSuc->Mark)
            N->OldSuc = !N->OldPred->Mark ? N->OldPred : First;
        N->Mark = N;
    } while ((N = N->OldSuc) != First);
    do
        N->OldSuc->Pred = N;
    while ((N = N->Suc = N->OldSuc) != First);
    if (PenaltyMode) {
        GainType NewCost1 = 0;
        CurrentPenalty = PLUS_INFINITY;
        NewPenalty = Penalty();
        do
            NewCost1 += C(N, N->Suc) - N->Pi - N->Suc->Pi;
        while ((N = N->Suc) != First);
        NewCost1 /= Precision;
        if (NewPenalty > Penalty1 ||
            (NewPenalty == Penalty1 && NewCost1 >= Cost1)) {
            N = FirstNode;
            do
                N->SucSaved->Pred = N;
            while ((N = N->Suc = N->SucSaved) != FirstNode);
            CurrentPenalty = Penalty1;
            RouteNodes = RouteNodes1;
            RouteScore = RouteScore1;
            RouteCost = RouteCost1;
            return Cost1;
        }
        CurrentPenalty = NewPenalty;
    } else if (Penalty) {
        GainType SavedGain = CurrentGain;
        CurrentGain = 1;
        CurrentPenalty = Penalty1 <= Penalty2 ? Penalty1 : Penalty2;
        NewPenalty = Penalty();
        CurrentGain = SavedGain;
        if (NewPenalty > Penalty1 || NewPenalty > Penalty2) {
            N = FirstNode;
            do
                N->SucSaved->Pred = N;
            while ((N = N->Suc = N->SucSaved) != FirstNode);
            CurrentPenalty = Penalty1;
            RouteNodes = RouteNodes1;
            RouteScore = RouteScore1;
            RouteCost = RouteCost1;
            return Cost1;
        }
        CurrentPenalty = NewPenalty;
    }
    Hash = 0;
    Cost1 = 0;
    do {
        Cost1 += C(N, N->OldSuc) - N->Pi - N->OldSuc->Pi;
        Hash ^= Rand[N->Id] * Rand[N->OldSuc->Id];
    } while ((N = N->Suc) != First);
    Cost1 /= Precision;
    if (TraceLevel >= 2) {
        printff("GPX2: ");
        if (Penalty)
            printff(GainFormat "_" GainFormat "\n",
                    (ProblemType == MSCTSP ? -1 : 1) *
                    CurrentPenalty,
                    (ProblemType == MSCTSP ? -1 : 1) *
                    Cost1);
        else
            printff(GainFormat "\n", Cost1);
    }
    return Cost1;
}
