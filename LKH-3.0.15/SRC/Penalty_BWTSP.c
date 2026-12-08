#include "LKH.h"
#include "Segment.h"

GainType Penalty_BWTSP(void)
{
    Node *N = &NodeSet[1], *NextN, *CurrentNode;
    int Forward = SUCC(N)->Id != N->Id + DimensionSaved;
    GainType Cost, P = 0;
    int WhiteCount;
    static Node *StartNode = 0;

    if (!StartNode)
        StartNode = N;
    if (StartNode->Id > DimensionSaved)
        StartNode -= DimensionSaved;
    N = StartNode;
    do {
        CurrentNode = N;
        WhiteCount = 0;
        Cost = 0;
        /* Sum the costs of all tour edges from the black node N to the
           next black node. For an asymmetric instance (node-twin
           transformation) the edge between a node and its twin is not
           part of the route and is skipped; only real white nodes are
           counted */
        do {
            NextN = Forward ? SUCC(N) : PREDD(N);
            if (abs(N->Id - NextN->Id) != DimensionSaved)
                Cost += C(N, NextN) - N->Pi - NextN->Pi;
            N = NextN;
            if (N->Id > BWTSP_B && N->Id <= DimensionSaved)
                WhiteCount++;
        } while (N->Id > BWTSP_B);
        Cost /= Precision;
        if (Cost > BWTSP_L)
            P += Cost - BWTSP_L;
        if (WhiteCount > BWTSP_Q)
            P += WhiteCount - BWTSP_Q;
        if (P > CurrentPenalty ||
            (P == CurrentPenalty && CurrentGain <= 0)) {
            StartNode = CurrentNode;
            return CurrentPenalty + (CurrentGain > 0);
        }
    } while (N != StartNode);
    return P;
}
