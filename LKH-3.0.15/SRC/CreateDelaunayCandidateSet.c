#include "LKH.h"
#include "Delaunay.h"
#include "GeoConversion.h"

/*
 * The CreateDelaunayCandidateSet function determines for each node its set
 * of incident candidate edges. The edges are found by Delaunay triangulation.
 *
 * For geographic instances (GEO, GEOM, GEO_MEEUS and GEOM_MEEUS) the
 * triangulation is made on the sphere. The nodes are mapped to the plane
 * by stereographic projection, which maps circles on the sphere to circles
 * in the plane. Hence, the Delaunay triangulation of the projected nodes
 * is the Delaunay triangulation on the sphere, except for the triangles
 * whose circumcircles contain the point of projection. The edges of two
 * triangulations are used: from the north pole and from the south pole.
 *
 * The function is called from CreateCandidateSet.
 */

static void AddDelaunayEdges(double *Lat, double *Lon);
static void Project(int Pole, double *Lat, double *Lon);

void CreateDelaunayCandidateSet(void)
{
    Node *From;
    double *Lat, *Lon;
    int i;

    if (TraceLevel >= 2)
        printff("Creating Delaunay candidate set ... ");
    if (MaxCandidates == 0) {
        AddTourCandidates();
        From = FirstNode;
        do {
            if (!From->CandidateSet)
                eprintf("MAX_CANDIDATES = 0: No candidates");
        } while ((From = From->Suc) != FirstNode);
        if (TraceLevel >= 2)
            printff("done\n");
        return;
    }

    if (OriginalWeightType == GEO || OriginalWeightType == GEOM ||
        OriginalWeightType == GEO_MEEUS || OriginalWeightType == GEOM_MEEUS) {
        /* Save the coordinates */
        Lat = (double *) malloc(Dimension * sizeof(double));
        Lon = (double *) malloc(Dimension * sizeof(double));
        From = FirstNode;
        i = 0;
        do {
            Lat[i] = From->X;
            Lon[i++] = From->Y;
        } while ((From = From->Suc) != FirstNode);
        Project(1, Lat, Lon);
        AddDelaunayEdges(Lat, Lon);
        Project(-1, Lat, Lon);
        AddDelaunayEdges(Lat, Lon);
        free(Lat);
        free(Lon);
    } else
        AddDelaunayEdges(0, 0);
    AddTourCandidates();
    if (ExtraCandidates < 2) {
        /* Add quadrant neighbors if any node has less than two candidates.
           That is, if it should happen that delaunay_edges fails. */
        From = FirstNode;
        do {
            if (From->CandidateSet == 0 ||
                From->CandidateSet[0].To == 0 ||
                From->CandidateSet[1].To == 0) {
                if (TraceLevel >= 2)
                    printff("*** Not feasible ***\n");
                AddExtraCandidates(2, QUADRANT, 1);
                break;
            }
        } while ((From = From->Suc) != FirstNode);
    }
    if (TraceLevel >= 2)
        printff("done\n");
}

/*
 * The AddDelaunayEdges function adds the edges of the Delaunay
 * triangulation of the nodes to the candidate set. If Lat is not null,
 * the coordinates of the nodes are projected, and they are restored from
 * Lat and Lon (in the order of the node list) before the costs of the
 * edges are computed.
 */

static void AddDelaunayEdges(double *Lat, double *Lon)
{
    Node *From, *To;
    point *u, *v;
    edge *e_start, *e;
    int d, i, Count;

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
        From = &NodeSet[u->id];
        e_start = e = u->entry_pt;
        Count = 0;
        do {
            v = Other_point(e, u);
            if (u < v) {
                To = &NodeSet[v->id];
                d = D(From, To);
                AddCandidate(From, To, d, 1);
                AddCandidate(To, From, d, 1);
            }
        } while ((e = Next(e, u)) != e_start && ++Count < Dimension);
    }
    free_memory();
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
