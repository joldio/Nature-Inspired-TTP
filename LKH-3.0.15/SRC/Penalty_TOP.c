#include "LKH.h"
#include "Segment.h"

/*
 * The Penalty_TOP function returns the negated total score of the routes
 * (only the nodes that can be visited within CostLimit count).
 *
 * The cost of ending a route at a node, (C(N, EndNode) - N->Pi -
 * EndNode->Pi) / Precision, depends only on the node, so it is computed
 * once for all nodes and stored in EndCost.
 */

GainType Penalty_TOP(void)
{
    static GainType *EndCost = 0;
    static int EndCostDimension = 0;
    Node *EndNode = &NodeSet[Dim];
    Node *N, *PredN, *NextN;
    GainType Score = 0, TotalScore = 0, PathCost, Cost;
    int i, Forward = SUCC(Depot)->Id != Depot->Id + DimensionSaved;

    if (EndCostDimension != Dimension) {
        free(EndCost);
        EndCost = (GainType *) malloc((Dimension + 1) * sizeof(GainType));
        for (i = 1; i <= Dimension; i++) {
            N = &NodeSet[i];
            EndCost[i] = (C(N, EndNode) - N->Pi - EndNode->Pi) / Precision;
        }
        EndCostDimension = Dimension;
    }
    for (i = 0; i < Salesmen; i++) {
        N = i == 0 ? Depot : &NodeSet[Dim + i];
        Score = RouteScore = 0;
        PathCost = 0;
        do {
            Score += N->Score;
            PredN = Forward ? PREDD(N) : SUCC(N);
            Cost = PathCost + EndCost[PredN->Id];
            if (Cost <= CostLimit)
                RouteScore = Score;
            NextN = Forward ? SUCC(N) : PREDD(N);
            if (NextN - DimensionSaved == EndNode)
                NextN = Forward ? SUCC(EndNode) : PREDD(EndNode);
            PathCost += (C(N, NextN) - N->Pi - NextN->Pi) / Precision;
            N = Forward ? SUCC(NextN) : PREDD(NextN);
        } while (N->DepotId == 0 && PathCost <= CostLimit);
        TotalScore += RouteScore;
    }
    return -TotalScore;
}
