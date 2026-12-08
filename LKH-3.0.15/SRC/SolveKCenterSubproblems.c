#include "LKH.h"

/*
 * The SolveKCenterSubproblems function attempts to improve a given tour
 * by means of a partitioning scheme based on approximate K-center clustering.
 *
 * The overall region containing the nodes is subdivided into K clusters,
 * where K = ceil(Dimension/SubproblemSize). Each cluster together with
 * the given tour induces a subproblem consisting of all nodes in the
 * cluster and with edges fixed between nodes that are connected by tour
 * segments whose interior points do not belong to the cluster.
 *
 * If an improvement is found, the new tour is written to TourFile.
 * The original tour is given by the SubproblemSuc references of the nodes.
 */

static void KCenterClustering(int K);

void SolveKCenterSubproblems(void)
{
    Node *N;
    GainType GlobalBestCost, OldGlobalBestCost;
    double EntryTime = GetTime();
    int CurrentSubproblem, Subproblems;

    AllocateStructures();
    ReadPenalties();

    /* Compute upper bound for the original problem */
    GlobalBestCost = 0;
    N = FirstNode;
    do {
        if (!Fixed(N, N->SubproblemSuc))
            GlobalBestCost += Distance(N, N->SubproblemSuc);
        N->Subproblem = 0;
    }
    while ((N = N->SubproblemSuc) != FirstNode);
    if (TraceLevel >= 1) {
        if (TraceLevel >= 2)
            printff("\n");
        printff("*** K-center partitioning *** [Cost = " GainFormat "]\n",
                GlobalBestCost);
    }

    Subproblems = (int) ceil((double) Dimension / SubproblemSize);
    KCenterClustering(Subproblems);
    for (CurrentSubproblem = 1;
         CurrentSubproblem <= Subproblems; CurrentSubproblem++) {
        OldGlobalBestCost = GlobalBestCost;
        SolveSubproblem(CurrentSubproblem, Subproblems, &GlobalBestCost);
        if (SubproblemsCompressed && GlobalBestCost == OldGlobalBestCost)
            SolveCompressedSubproblem(CurrentSubproblem, Subproblems,
                                      &GlobalBestCost);
    }
    printff("\nCost = " GainFormat, GlobalBestCost);
    if (Optimum != MINUS_INFINITY && Optimum != 0)
        printff(", Gap = %0.4f%%",
                100.0 * (GlobalBestCost - Optimum) / Optimum);
    printff(", Time = %0.2f sec. %s\n", fabs(GetTime() - EntryTime),
            GlobalBestCost < Optimum ? "<" : GlobalBestCost ==
            Optimum ? "=" : "");
    if (SubproblemBorders && Subproblems > 1)
        SolveSubproblemBorderProblems(Subproblems, &GlobalBestCost);
}

/*
 * The KCenterClustering function performs K-center clustering. Each node
 * is given a unique cluster number in its Subproblem field.
 */

static void KCenterClustering(int K)
{
    Node **Center, **Order, *N, *C, *Next = 0;
    int d, dMax, i, j, n, *Cost, *Sub;

    Center = (Node **) calloc((K + 1), sizeof(Node *));
    n = 0;
    N = FirstNode;
    do
        n++;
    while ((N = N->Suc) != FirstNode);
    /* Keep the nodes, their costs and their clusters in arrays
       (in tour order) for fast access */
    Order = (Node **) malloc(n * sizeof(Node *));
    Cost = (int *) malloc(n * sizeof(int));
    Sub = (int *) malloc(n * sizeof(int));

    /* Pick first cluster arbitrarily */
    Center[1] = &NodeSet[Random() % Dimension + 1];
    /* Assign all cities to cluster1 */
    dMax = INT_MIN;
    j = 0;
    N = FirstNode;
    do {
        Order[j] = N;
        Sub[j] = 1;
        if ((Cost[j] = Distance(N, Center[1])) > dMax) {
            Next = N;
            dMax = Cost[j];
        }
        j++;
    } while ((N = N->Suc) != FirstNode);
    for (i = 2; i <= K; i++) {
        /* Take as the cluster center Center[i] a city furthest from
         * Center[1..i-1]. The next center is found during the update. */
        C = Center[i] = Next;
        dMax = INT_MIN;
        for (j = 0; j < n; j++) {
            if ((d = Distance(Order[j], C)) < Cost[j]) {
                Cost[j] = d;
                Sub[j] = i;
            }
            if (Cost[j] > dMax) {
                Next = Order[j];
                dMax = Cost[j];
            }
        }
    }
    for (j = 0; j < n; j++) {
        Order[j]->Cost = Cost[j];
        Order[j]->Subproblem = Sub[j];
    }
    free(Order);
    free(Cost);
    free(Sub);
    AdjustClusters(K, Center);
    free(Center);
}
