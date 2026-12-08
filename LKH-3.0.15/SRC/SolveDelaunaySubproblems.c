#include "LKH.h"
#include "Delaunay.h"
#include "GeoConversion.h"

/*
 * The SolveDelaunaySubproblems function attempts to improve a given tour
 * by means of a partitioning scheme based on Delaunay clustering.
 *
 * The set of nodes is subdivided into clusters, with at most SubproblemSize
 * nodes in each one. Each cluster together with the given tour induces a
 * subproblem consisting of all nodes in the cluster, and with edges fixed
 * between nodes that are connected by tour segments whose interior points
 * do not belong the cluster.
 *
 * For geographic instances the triangulation is made on the sphere (see
 * CreateDelaunayCandidateSet.c).
 *
 * If an improvement is found, the new tour is written to TourFile.
 * The original tour is given by the SubproblemSuc references of the nodes.
 */

static int DelaunayClustering(int MaxClusterSize);

void SolveDelaunaySubproblems(void)
{
    Node *N;
    GainType GlobalBestCost, OldGlobalBestCost;
    int CurrentSubproblem, Subproblems;
    double EntryTime = GetTime();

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
        printff("*** Delaunay partitioning *** [Cost = " GainFormat "]\n",
                GlobalBestCost);
    }
    Subproblems = DelaunayClustering(SubproblemSize);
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

typedef struct Edge {
    Node *From, *To;
    int Cost;
} Edge;

static int compareCost(const void *e1, const void *e2)
{
    int d1 = ((Edge *) e1)->Cost;
    int d2 = ((Edge *) e2)->Cost;
    return d1 < d2 ? -1 : d1 == d2 ? 0 : 1;
}

static int compareFromTo(const void *e1, const void *e2)
{
    int From1 = ((Edge *) e1)->From->Id;
    int To1 = ((Edge *) e1)->To->Id;
    int From2 = ((Edge *) e2)->From->Id;
    int To2 = ((Edge *) e2)->To->Id;
    return From1 < From2 ? -1 : From1 > From2 ? 1 : To1 - To2;
}

#define Size V

/*
 * The AddDelaunayEdges function adds the edges of the Delaunay
 * triangulation of the nodes, which are not already in EdgeSet[0:Count-1],
 * to EdgeSet, and returns the new number of edges. If Lat is not null,
 * the coordinates of the nodes are projected, and they are restored from
 * Lat and Lon (in the order of the node list) before the costs of the
 * edges are computed.
 */

static int AddDelaunayEdges(Edge ** EdgeSet, int Count,
                            double *Lat, double *Lon)
{
    int Count1 = Count, New = 0, i;
    Edge Key;
    Node *From, *To;
    point *u, *v;
    edge *e_start, *e;

    delaunay(Dimension);
    if (Lat) {
        From = FirstNode;
        i = 0;
        do {
            From->X = Lat[i];
            From->Y = Lon[i++];
        } while ((From = From->Suc) != FirstNode);
    }
    for (i = 0; i < Dimension; i++) {
        u = &p_array[i];
        e_start = e = u->entry_pt;
        do {
            v = Other_point(e, u);
            if (u->id < v->id)
                New++;
        } while ((e = Next(e, u)) != e_start);
    }
    *EdgeSet = (Edge *) realloc(*EdgeSet, (Count + New) * sizeof(Edge));
    if (Count1 > 0)
        qsort(*EdgeSet, Count1, sizeof(Edge), compareFromTo);
    for (i = 0; i < Dimension; i++) {
        u = &p_array[i];
        e_start = e = u->entry_pt;
        do {
            v = Other_point(e, u);
            if (u->id < v->id) {
                Key.From = From = &NodeSet[u->id];
                Key.To = To = &NodeSet[v->id];
                if (Count1 > 0 &&
                    bsearch(&Key, *EdgeSet, Count1, sizeof(Edge),
                            compareFromTo))
                    continue;
                (*EdgeSet)[Count].From = From;
                (*EdgeSet)[Count].To = To;
                (*EdgeSet)[Count++].Cost =
                    FixedOrCommon(From, To) ? INT_MIN :
                    Distance(From, To) * Precision + From->Pi + To->Pi;
            }
        } while ((e = Next(e, u)) != e_start);
    }
    free_memory();
    return Count;
}

/*
 * The Project function sets the coordinates of each node to its
 * stereographic projection from the north pole (Pole = 1) or the south
 * pole (Pole = -1). Lat and Lon contain the latitudes and longitudes of
 * the nodes, in the order of the node list.
 */

static void Project(int Pole, double *Lat, double *Lon)
{
    Node *N = FirstNode;
    double lat, lon;
    int i = 0, DegreesMinutes =
        OriginalWeightType == GEO || OriginalWeightType == GEO_MEEUS;

    do {
        lat = Lat[i];
        lon = Lon[i++];
        if (DegreesMinutes) {
            lat = (int) lat + 5.0 * (lat - (int) lat) / 3.0;
            lon = (int) lon + 5.0 * (lon - (int) lon) / 3.0;
        }
        Stereographic(lat, lon, Pole, &N->X, &N->Y);
    } while ((N = N->Suc) != FirstNode);
}

static int DelaunayClustering(int MaxClusterSize)
{
    int Count = 0, i;
    Edge *EdgeSet = 0;
    Node *N, *F, *T;
    double *Lat, *Lon;

    if (OriginalWeightType == GEO || OriginalWeightType == GEOM ||
        OriginalWeightType == GEO_MEEUS || OriginalWeightType == GEOM_MEEUS) {
        /* Save the coordinates */
        Lat = (double *) malloc(Dimension * sizeof(double));
        Lon = (double *) malloc(Dimension * sizeof(double));
        N = FirstNode;
        i = 0;
        do {
            Lat[i] = N->X;
            Lon[i++] = N->Y;
        } while ((N = N->Suc) != FirstNode);
        Project(1, Lat, Lon);
        Count = AddDelaunayEdges(&EdgeSet, Count, Lat, Lon);
        Project(-1, Lat, Lon);
        Count = AddDelaunayEdges(&EdgeSet, Count, Lat, Lon);
        free(Lat);
        free(Lon);
    } else
        Count = AddDelaunayEdges(&EdgeSet, Count, 0, 0);
    qsort(EdgeSet, Count, sizeof(Edge), compareCost);

    /* Union-Find with path compression */
    N = FirstNode;
    do {
        N->Next = N;
        N->Size = 1;
    } while ((N = N->Suc) != FirstNode);
    for (i = 0; i < Count; i++) {
        for (F = EdgeSet[i].From; F != F->Next;)
            F = F->Next = F->Next->Next;
        for (T = EdgeSet[i].To; T != T->Next;)
            T = T->Next = T->Next->Next;
        if (F != T && F->Size + T->Size <= MaxClusterSize) {
            if (F->Size < T->Size) {
                F->Next = T;
                T->Size += F->Size;
            } else {
                T->Next = F;
                F->Size += T->Size;
            }
        }
    }
    free(EdgeSet);

    Count = 0;
    N = FirstNode;
    do {
        if (N->Next == N && N->Size > 3)
            N->Subproblem = ++Count;
    } while ((N = N->Suc) != FirstNode);
    do {
        for (T = N; T != T->Next;)
            T = T->Next = T->Next->Next;
        N->Subproblem = T->Subproblem;
    } while ((N = N->Suc) != FirstNode);
    return Count;
}
