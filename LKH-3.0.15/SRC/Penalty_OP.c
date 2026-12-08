#include "LKH.h"
#include "Segment.h"

/*
 * The cost of returning from a node to the depot, (C(N, Depot) - N->Pi -
 * Depot->Pi) / Precision, depends only on the node, so it is computed once
 * for all nodes and stored in DepotCost.
 */

GainType Penalty_OP(void)
{
    static GainType *DepotCost = 0;
    static int DepotCostDimension = 0;
    Node *N, *NextN, *PredN;
    GainType Score = 0, PathCost = 0, Cost;
    int Forward = SUCC(Depot)->Id != Depot->Id + DimensionSaved;

    RouteNodes = 0;
    RouteCost = 0;
    Score = 0;
    if (DepotCostDimension != Dimension) {
        int i;
        free(DepotCost);
        DepotCost = (GainType *) malloc((Dimension + 1) * sizeof(GainType));
        for (i = 1; i <= Dimension; i++) {
            N = &NodeSet[i];
            DepotCost[i] = (C(N, Depot) - N->Pi - Depot->Pi) / Precision;
        }
        DepotCostDimension = Dimension;
    }
    N = Depot;
    do {
        Score += N->Score;
        PredN = Forward ? PREDD(N) : SUCC(N);
        Cost = PathCost + DepotCost[PredN->Id];
        if (Cost <= CostLimit) {
            RouteNodes++;
            RouteScore = -Score;
            RouteCost = Cost;
        }
        NextN = Forward ? SUCC(N) : PREDD(N);
        PathCost += (C(N, NextN) - N->Pi - NextN->Pi) / Precision;
        N = Forward ? SUCC(NextN) : PREDD(NextN);
    } while (N != Depot && PathCost <= CostLimit);
    return RouteScore;
}
