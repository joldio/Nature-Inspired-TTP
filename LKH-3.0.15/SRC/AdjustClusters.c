#include "LKH.h"
#include "Heap.h"

/*
 * The AdjustClusters function adjusts K clusters with centers Center
 * so that they all have a size less than SubproblemSize.
 *
 * The function is called from KMeansClustering and KCenterClustering.
 */

void AdjustClusters(int K, Node ** Center)
{
    int d, i, j;
    Node *N, **First, **Last;
    int *Size;

    Size = (int *) calloc((K + 1), sizeof(int));
    First = (Node **) calloc((K + 1), sizeof(Node *));
    Last = (Node **) calloc((K + 1), sizeof(Node *));
    /* Link the nodes of each cluster in tour order */
    N = FirstNode;
    do {
        Size[i = N->Subproblem]++;
        N->Next = 0;
        if (!First[i])
            First[i] = N;
        else
            Last[i]->Next = N;
        Last[i] = N;
    } while ((N = N->Suc) != FirstNode);

    /* Remove nodes from clusters with size > SubproblemSize */
    for (i = 1; i <= K; i++) {
        if (Size[i] > SubproblemSize) {
            for (N = First[i]; N; N = N->Next) {
                N->Rank = -N->Cost;
                HeapLazyInsert(N);
            }
            Heapify();
            for (j = 1; j <= SubproblemSize; j++)
                HeapDeleteMin();
            while ((N = HeapDeleteMin()))
                N->Subproblem = 0;
            Size[i] = SubproblemSize;
        }
    }
    /* Insert removed nodes into cluster with size < SubproblemSize */
    N = FirstNode;
    do {
        if (N->Subproblem == 0) {
            N->Cost = INT_MAX;
            j = 0;
            for (i = 1; i <= K; i++) {
                if (Size[i] < SubproblemSize &&
                    (d = Distance(N, Center[i])) < N->Cost) {
                    N->Cost = d;
                    j = i;
                }
            }
            Size[N->Subproblem = j]++;
        }
    } while ((N = N->Suc) != FirstNode);
    free(Size);
    free(First);
    free(Last);
}
