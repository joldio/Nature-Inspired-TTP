#include "LKH.h"

/*
 * The CreateNNCandidateSet function creates for each node
 * a candidate set consisting of the K least costly neighbor edges.
 *
 * Time complexity is O(K*N*N).
 *
 * The function is called from the CreateCandidateSet and
 * AddExtraCandidates functions. It is used for instances without
 * coordinates (2-D and 3-D instances use the K-d tree search of
 * CreateNearestNeighborCandidateSet).
 *
 * As in CreateNearestNeighborCandidateSet, nodes with two fixed edges
 * get no candidates and are not candidates, and an edge is only a
 * candidate if IsPossibleCandidate accepts it.
 */

static int compareX(const void *Na, const void *Nb);

void CreateNNCandidateSet(int K)
{
    Node **XNearList, **To, *Na, *Nb;
    int *Cost, d, a, b, k, Count, Forward, AllPossible;

    if (TraceLevel >= 2)
        printff("Creating NN candidate set ... \n");
    XNearList = (Node **) malloc(Dimension * sizeof(Node *));
    To = (Node **) malloc((K + 1) * sizeof(Node *));
    Cost = (int *) malloc((K + 1) * sizeof(int));
    for (Na = FirstNode, k = 0; k < Dimension; Na = Na->Suc, k++)
        XNearList[k] = Na;
    qsort(XNearList, Dimension, sizeof(Node *), compareX);
    /* If AllPossible is 1, IsPossibleCandidate need not be called */
    AllPossible = AllEdgesPossible();
    for (a = 0; a < Dimension; a++) {
        Na = XNearList[a];
        Count = 0;
        if (K <= 0 || Na->FixedTo2)
            continue;
        for (Forward = 0; Forward <= 1; Forward++) {
            b = Forward ? a + 1 : a - 1;
            for (; b >= 0 && b < Dimension; b = Forward ? b + 1 : b - 1) {
                Nb = XNearList[b];
                if (Nb->FixedTo2 ||
                    (!AllPossible && !IsPossibleCandidate(Na, Nb)))
                    continue;
                d = Distance(Na, Nb);
                k = Count < K ? Count++ : K;
                while (k > 0 && d < Cost[k - 1]) {
                    To[k] = To[k - 1];
                    Cost[k] = Cost[k - 1];
                    k--;
                }
                To[k] = Nb;
                Cost[k] = d;
            }
        }
        for (k = 0; k < Count; k++)
            AddCandidate(Na, To[k], D(Na, To[k]), 2);
    }
    free(Cost);
    free(To);
    free(XNearList);
    if (TraceLevel >= 2)
        printff("done\n");
}

/*
 * Nodes with equal coordinates (for example, nodes without coordinates)
 * are ordered by their Id, so that the result does not depend on the
 * qsort implementation.
 */

static int compareX(const void *Na, const void *Nb)
{
    double x1 = (*(Node **) Na)->X;
    double y1 = (*(Node **) Na)->Y;
    double x2 = (*(Node **) Nb)->X;
    double y2 = (*(Node **) Nb)->Y;
    int id1 = (*(Node **) Na)->Id;
    int id2 = (*(Node **) Nb)->Id;
    return x1 < x2 ? -1 : x1 > x2 ? 1 : y1 < y2 ? -1 : y1 > y2 ? 1 :
        id1 < id2 ? -1 : id1 > id2 ? 1 : 0;
}
