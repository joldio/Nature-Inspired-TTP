#include "LKH.h"

/*
 * This file contains the CreateQuadrantCandidateSet function
 * and the CreateNearestNeighborCandidateSet function.
 */

static void NearestQuadrantNeighbors(Node * N, int Q, int K);
static int Contains2D(Node * T, int Q, Node * N);
static int Contains3D(Node * T, int Q, Node * N);
static int BoxOverlaps2D(Node * T, int Q, Node * N);
static int BoxOverlaps3D(Node * T, int Q, Node * N);
static void ComputeBounds(int start, int end);
static void ComputeRanges(void);
static double Degrees(double v);
static double FromDegrees(double v);

typedef int (*ContainsFunction) (Node * T, int Q, Node * N);
typedef int (*BoxOverlapsFunction) (Node * T, int Q, Node * N);

#define RAD (3.14159265358979323846 / 180)

static Node **KDTree;
static Candidate *CandidateSet;
static double *XMin, *XMax, *YMin, *YMax, *ZMin, *ZMax;
static int Candidates, Radius;
static ContainsFunction Contains;
static BoxOverlapsFunction BoxOverlaps;
static int Level = 0;
static int Wrap, DegreesMinutes;
static double RangeLo[3], RangeHi[3];

/*
 * The CreateQuadrantCandidateSet function creates for each node
 * a candidate set consisting of the K/L least costly neighbor edges
 * in each of the L geometric quadrants around the node, where L
 * is 4 for 2-D instances, and 8 for 3-D instances.
 * If these totals less than K nodes, the candidate set is
 * augmented by the nearest remaining nodes overall to bring
 * the total up to K.
 *
 * The function is called from the CreateCandidateSet and
 * AddExtraCandidates functions.
 */

void CreateQuadrantCandidateSet(int K)
{
    Node *From, *To;
    Candidate *NFrom;
    int L, Q, CandPerQ, Added, i;

    if (K <= 0)
        return;
    if (TraceLevel >= 2)
        printff("Creating quadrant candidate set ... ");
    KDTree = BuildKDTree(1);
    XMin = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    XMax = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    YMin = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    YMax = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    if (CoordType == THREED_COORDS) {
        ZMin = (double *) malloc((1 + DimensionSaved) * sizeof(double));
        ZMax = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    }
    ComputeBounds(0, Dimension - 1);
    ComputeRanges();
    Contains = CoordType == THREED_COORDS ? Contains3D : Contains2D;
    BoxOverlaps =
        CoordType == THREED_COORDS ? BoxOverlaps3D : BoxOverlaps2D;
    L = CoordType == THREED_COORDS ? 8 : 4;
    CandPerQ = K / L;
    CandidateSet = (Candidate *) malloc((K + 1) * sizeof(Candidate));

    From = FirstNode;
    do {
        if (FixedOrCommonCandidates(From) == 2)
            continue;
        Added = 0;
        for (Q = 1; Q <= L; Q++) {
            NearestQuadrantNeighbors(From, Q, CandPerQ);
            for (i = 0; i < Candidates; i++) {
                To = CandidateSet[i].To;
                if (AddCandidate(From, To, D(From, To), 1))
                    Added++;
            }
        }
        if (K > Added) {
            NearestQuadrantNeighbors(From, 0, K - Added);
            for (i = 0; i < Candidates; i++) {
                To = CandidateSet[i].To;
                AddCandidate(From, To, D(From, To), 2);
            }
        }
    } while ((From = From->Suc) != FirstNode);

    free(CandidateSet);
    free(KDTree);
    free(XMin);
    free(XMax);
    free(YMin);
    free(YMax);
    if (CoordType == THREED_COORDS) {
        free(ZMin);
        free(ZMax);
    }
    if (Level == 0 && Wrap == 1) {
        Candidate **SavedCandidateSet;
        SavedCandidateSet =
           (Candidate **) malloc((1 + DimensionSaved) *
                                 sizeof(Candidate *));
        if (TraceLevel >= 2)
            printff("done\n");
        From = FirstNode;
        while ((From = From->Suc) != FirstNode)
            if ((From->Y > 0) != (FirstNode->Y > 0))
                break;
        if (From != FirstNode) {
            /* Transform longitude (180 and -180 map to 0) */
            From = FirstNode;
            do {
                SavedCandidateSet[From->Id] = From->CandidateSet;
                From->CandidateSet = 0;
                From->Zc = From->Y;
                From->Y = Degrees(From->Y);
                From->Y += From->Y > 0 ? -180 : 180;
                From->Y = FromDegrees(From->Y);
            } while ((From = From->Suc) != FirstNode);
            Level++;
            CreateQuadrantCandidateSet(K);
            Level--;
            From = FirstNode;
            do
                From->Y = From->Zc;
            while ((From = From->Suc) != FirstNode);
            do {
                Candidate *QCandidateSet = From->CandidateSet;
                From->CandidateSet = SavedCandidateSet[From->Id];
                if (QCandidateSet) {
                    for (NFrom = QCandidateSet; (To = NFrom->To); NFrom++)
                        AddCandidate(From, To, NFrom->Cost, NFrom->Alpha);
                    free(QCandidateSet);
                }
            } while ((From = From->Suc) != FirstNode);
            free(SavedCandidateSet);
        }
    }
    if (Level == 0) {
        ResetCandidateSet();
        AddTourCandidates();
        if (CandidateSetSymmetric)
            SymmetrizeCandidateSet();
        if (TraceLevel >= 2)
            printff("done\n");
    }
}

/*
 * The CreateNearestNeighborCandidateSet function creates for each node
 * a candidate set consisting of the K least costly neighbor edges.
 *
 * The function is called from the CreateCandidateSet and
 * AddExtraCandidates functions.
 */

void CreateNearestNeighborCandidateSet(int K)
{
    Node *From, *To;
    int i;

    if (TraceLevel >= 2)
        printff("Creating nearest neighbor candidate set ... ");
    KDTree = BuildKDTree(1);
    XMin = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    XMax = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    YMin = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    YMax = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    if (CoordType == THREED_COORDS) {
        ZMin = (double *) malloc((1 + DimensionSaved) * sizeof(double));
        ZMax = (double *) malloc((1 + DimensionSaved) * sizeof(double));
    }
    ComputeBounds(0, Dimension - 1);
    ComputeRanges();
    Contains = CoordType == THREED_COORDS ? Contains3D : Contains2D;
    BoxOverlaps =
        CoordType == THREED_COORDS ? BoxOverlaps3D : BoxOverlaps2D;
    CandidateSet = (Candidate *) malloc((K + 1) * sizeof(Candidate));

    From = FirstNode;
    do {
        NearestQuadrantNeighbors(From, 0, K);
        for (i = 0; i < Candidates; i++) {
            To = CandidateSet[i].To;
            AddCandidate(From, To, D(From, To), 1);
        }
    } while ((From = From->Suc) != FirstNode);

    free(CandidateSet);
    free(KDTree);
    free(XMin);
    free(XMax);
    free(YMin);
    free(YMax);
    if (CoordType == THREED_COORDS) {
        free(ZMin);
        free(ZMax);
    }
    if (Level == 0) {
        ResetCandidateSet();
        AddTourCandidates();
        if (CandidateSetSymmetric)
            SymmetrizeCandidateSet();
        if (TraceLevel >= 2)
            printff("done\n");
    }
}

/*
 * The ComputeBounds function computes the bounding boxes
 * for the K-d tree nodes.
 */

static void ComputeBounds(int start, int end)
{
    if (start <= end) {
        int mid = (start + end) / 2, i;
        Node *T = KDTree[mid];
        XMin[T->Id] = YMin[T->Id] = DBL_MAX;
        XMax[T->Id] = YMax[T->Id] = -DBL_MAX;
        if (CoordType == THREED_COORDS) {
            ZMin[T->Id] = DBL_MAX;
            ZMax[T->Id] = -DBL_MAX;
        }
        for (i = start; i <= end; i++) {
            Node *N = KDTree[i];
            if (N == T)
                continue;
            if (N->X < XMin[T->Id])
                XMin[T->Id] = N->X;
            if (N->X > XMax[T->Id])
                XMax[T->Id] = N->X;
            if (N->Y < YMin[T->Id])
                YMin[T->Id] = N->Y;
            if (N->Y > YMax[T->Id])
                YMax[T->Id] = N->Y;
            if (CoordType == THREED_COORDS) {
                if (N->Z < ZMin[T->Id])
                    ZMin[T->Id] = N->Z;
                if (N->Z > ZMax[T->Id])
                    ZMax[T->Id] = N->Z;
            }
        }
        ComputeBounds(start, mid - 1);
        ComputeBounds(mid + 1, end);
    }
}


/*
 * Geographic instances (GEO, GEOM, GEO_MEEUS and GEOM_MEEUS) wrap
 * around in longitude (Y), and toroidal instances (TOR_2D and TOR_3D)
 * wrap around in all coordinates. The ComputeRanges function sets Wrap
 * (0: no wraparound, 1: geographic, 2: toroidal) and computes the
 * coordinate ranges, RangeLo and RangeHi, of the nodes (longitudes in
 * degrees). DegreesMinutes is set to 1 if the coordinates are given as
 * DDD.MM (degrees and minutes).
 */

static void ComputeRanges(void)
{
    Node *N = FirstNode;
    double v;
    int axis;

    DegreesMinutes = OriginalWeightType == GEO ||
        OriginalWeightType == GEO_MEEUS;
    Wrap = DegreesMinutes || OriginalWeightType == GEOM ||
        OriginalWeightType == GEOM_MEEUS ? 1 :
        OriginalWeightType == TOR_2D || OriginalWeightType == TOR_3D ? 2 :
        0;
    if (!Wrap)
        return;
    for (axis = 0; axis <= 2; axis++) {
        RangeLo[axis] = DBL_MAX;
        RangeHi[axis] = -DBL_MAX;
    }
    do {
        for (axis = 0; axis <= 2; axis++) {
            v = axis == 0 ? N->X : axis == 1 ? N->Y : N->Z;
            if (Wrap == 1 && axis == 1)
                v = Degrees(v);
            if (v < RangeLo[axis])
                RangeLo[axis] = v;
            if (v > RangeHi[axis])
                RangeHi[axis] = v;
        }
    } while ((N = N->Suc) != FirstNode);
}


/*
 * The Degrees function converts a coordinate to degrees, and the
 * FromDegrees function converts degrees to a coordinate.
 */

static double Degrees(double v)
{
    return DegreesMinutes ? (int) v + 5.0 * (v - (int) v) / 3.0 : v;
}

static double FromDegrees(double v)
{
    return DegreesMinutes ? (int) v + 3.0 * (v - (int) v) / 5.0 : v;
}

#define Coord(N, axis) (axis == 0 ? (N)->X : axis == 1 ? (N)->Y : (N)->Z)

/*
 * The Contains2D function returns 1 if T belongs to 2-D quadrant Q
 * relative to N; otherwise 0.
 *
 *          Q = 2 | Q = 1
 *          ===== N =====
 *          Q = 3 | Q = 4
 *
 */

static int Contains2D(Node * T, int Q, Node * N)
{
    switch (Q) {
    case 1:
        return T->X >= N->X && T->Y >= N->Y;
    case 2:
        return T->X <= N->X && T->Y >= N->Y;
    case 3:
        return T->X <= N->X && T->Y <= N->Y;
    case 4:
        return T->X >= N->X && T->Y <= N->Y;
    default:
        return 1;
    }
}

/*
 * The Contains3D function returns 1 if T belongs to 3-D
 * quadrant Q relative to N; otherwise 0.
 *
 *          Q = 2 | Q = 1
 *          ===== N =====   for T.Z >= N.Z
 *          Q = 3 | Q = 4
 *
 *          Q = 6 | Q = 5
 *          ===== N =====   for T.Z <= N.Z
 *          Q = 7 | Q = 8
 */

static int Contains3D(Node * T, int Q, Node * N)
{
    switch (Q) {
    case 1:
        return T->X >= N->X && T->Y >= N->Y && T->Z >= N->Z;
    case 2:
        return T->X <= N->X && T->Y >= N->Y && T->Z >= N->Z;
    case 3:
        return T->X <= N->X && T->Y <= N->Y && T->Z >= N->Z;
    case 4:
        return T->X >= N->X && T->Y <= N->Y && T->Z >= N->Z;
    case 5:
        return T->X >= N->X && T->Y >= N->Y && T->Z <= N->Z;
    case 6:
        return T->X <= N->X && T->Y >= N->Y && T->Z <= N->Z;
    case 7:
        return T->X <= N->X && T->Y <= N->Y && T->Z <= N->Z;
    case 8:
        return T->X >= N->X && T->Y <= N->Y && T->Z <= N->Z;
    default:
        return 1;
    }
}

/*
 * The BoxOverlaps2D function returns 1 if T's bounding box
 * overlaps the 2-D quadrant Q relative to N; otherwise 0.
 */

static int BoxOverlaps2D(Node * T, int Q, Node * N)
{
    switch (Q) {
    case 1:
        return XMax[T->Id] >= N->X && YMax[T->Id] >= N->Y;
    case 2:
        return XMin[T->Id] <= N->X && YMax[T->Id] >= N->Y;
    case 3:
        return XMin[T->Id] <= N->X && YMin[T->Id] <= N->Y;
    case 4:
        return XMax[T->Id] >= N->X && YMin[T->Id] <= N->Y;
    default:
        return 1;
    }
}

/*
 * The BoxOverlaps3D function returns 1 if T's bounding box
 * overlaps the 3-D quadrant Q relative to N; otherwise 0.
 */

static int BoxOverlaps3D(Node * T, int Q, Node * N)
{
    switch (Q) {
    case 1:
        return XMax[T->Id] >= N->X && YMax[T->Id] >= N->Y &&
            ZMax[T->Id] >= N->Z;
    case 2:
        return XMin[T->Id] <= N->X && YMax[T->Id] >= N->Y &&
            ZMax[T->Id] >= N->Z;
    case 3:
        return XMin[T->Id] <= N->X && YMin[T->Id] <= N->Y &&
            ZMax[T->Id] >= N->Z;
    case 4:
        return XMax[T->Id] >= N->X && YMin[T->Id] <= N->Y &&
            ZMax[T->Id] >= N->Z;
    case 5:
        return XMax[T->Id] >= N->X && YMax[T->Id] >= N->Y &&
            ZMin[T->Id] <= N->Z;
    case 6:
        return XMin[T->Id] <= N->X && YMax[T->Id] >= N->Y &&
            ZMin[T->Id] <= N->Z;
    case 7:
        return XMin[T->Id] <= N->X && YMin[T->Id] <= N->Y &&
            ZMin[T->Id] <= N->Z;
    case 8:
        return XMax[T->Id] >= N->X && YMin[T->Id] <= N->Y &&
            ZMin[T->Id] <= N->Z;
    default:
        return 1;
    }
}

/*
 * The Overlaps function returns 1 if High is zero and the half
 * plane to the left of a point T overlaps quadrant Q relative
 * to a point N.
 * If High is not zero the Overlaps function returns 1 if the
 * half plane to the right of T overlaps quadrant Q relative to N.
 * Otherwise the function returns 0.
 *
 * The directions are relative to the given coordinate axis.
 * The parameter diff is <= 0 if T is to the left of N,
 * and >= 0 if T is to the right of N.
 */

static int Overlaps(int Q, double diff, int High, int axis)
{
    switch (Q) {
    case 1:
        return High || diff >= 0;
    case 2:
        return axis == 0 ? !High || diff <= 0 : High || diff >= 0;
    case 3:
        return axis <= 1 ? !High || diff <= 0 : High || diff >= 0;
    case 4:
        return axis == 1 ? !High || diff <= 0 : High || diff >= 0;
    case 5:
        return axis <= 1 ? High || diff >= 0 : !High || diff <= 0;
    case 6:
        return axis == 1 ? High || diff >= 0 : !High || diff <= 0;
    case 7:
        return !High || diff <= 0;
    case 8:
        return axis == 0 ? High || diff >= 0 : !High || diff <= 0;
    default:
        return 1;
    }
}

static int InCandidateSet(Node * N, Node * T)
{
    int i;
    for (i = 0; i < Candidates; i++)
        if (CandidateSet[i].To == T)
            return 1;
    return IsCandidate(N, T);
}

/*
 * The FarSideMayContain function returns 1 if the far side of the
 * splitting plane through T, as seen from N, may contain a node within
 * the search radius; otherwise 0.
 *
 * The function computes a point P on the far side whose distance to N
 * is a lower bound on the distance from N to any point on that side.
 * Normally, P is the projection of N on the plane. For a longitude
 * split in a geographic instance, P is the point of the meridian that
 * is closest to N. For geographic and toroidal instances the distance
 * across the wraparound is taken into account.
 */

static int FarSideMayContain(Node * N, Node * T, int axis, Node * P)
{
    double n, s, period, delta, lat;

    P->X = axis == 0 ? T->X : N->X;
    P->Y = axis == 1 ? T->Y : N->Y;
    P->Z = axis == 2 ? T->Z : N->Z;
    if (Wrap == 2 || (Wrap == 1 && axis == 1)) {
        n = Coord(N, axis);
        s = Coord(T, axis);
        if (Wrap == 1) {
            n = Degrees(n);
            s = Degrees(s);
        }
        period = Wrap == 1 ? 360 : GridSize;
        if (n <= s) {
            delta = s - n;
            if (period - (RangeHi[axis] - n) < delta)
                delta = period - (RangeHi[axis] - n);
        } else {
            delta = n - s;
            if (period - (n - RangeLo[axis]) < delta)
                delta = period - (n - RangeLo[axis]);
        }
        if (delta < 0)
            delta = 0;
        if (Wrap == 2) {
            if (axis == 0)
                P->X = N->X + delta;
            else if (axis == 1)
                P->Y = N->Y + delta;
            else
                P->Z = N->Z + delta;
        } else {
            if (delta >= 90)
                return 1;
            delta *= 0.999;
            lat = RAD * Degrees(N->X);
            P->X = FromDegrees(atan2(sin(lat), cos(lat) * cos(RAD * delta)) /
                               RAD);
            P->Y = FromDegrees(n + delta);
        }
    }
    return (!c || c(N, P) - N->Pi <= Radius) &&
        Distance(N, P) * Precision <= Radius;
}

/*
 * The NQN function searches KDTree[start:end] in an attempt to
 * find the K quad-nearest neighbors in quadrant Q relative to N.
 *
 * The function is called from the NearestQuadrantNeighbors
 * and the CreateNearestNeighborCandidateSet function.
 */

static void NQN(Node * N, int Q, int start, int end, int K, Node * P)
{
    int mid = (start + end) / 2, d;
    Node *T = KDTree[mid];
    int axis = T->Axis;

    if (K == 0 || N->FixedTo2)
        return;
    if (start <= end && T != N && !T->FixedTo2 &&
        Contains(T, Q, N) &&
        (!c || c(N, T) - N->Pi - T->Pi <= Radius) &&
        (d = Distance(N, T) * Precision) <= Radius &&
        IsPossibleCandidate(N, T) &&
        !InCandidateSet(N, T)) {
        int i = Candidates;
        while (--i >= 0 && d < CandidateSet[i].Cost)
            CandidateSet[i + 1] = CandidateSet[i];
        CandidateSet[i + 1].To = T;
        CandidateSet[i + 1].Cost = d;
        if (Candidates < K)
            Candidates++;
        if (Candidates == K)
            Radius = CandidateSet[Candidates - 1].Cost;
    }
    if (start < end && BoxOverlaps(T, Q, N)) {
        double diff = Coord(T, axis) - Coord(N, axis);
        if (diff >= 0) {
            if (Overlaps(Q, diff, 0, axis))
                NQN(N, Q, start, mid - 1, K, P);
            if (Overlaps(Q, diff, 1, axis) &&
                FarSideMayContain(N, T, axis, P))
                NQN(N, Q, mid + 1, end, K, P);
        } else {
            if (Overlaps(Q, diff, 1, axis))
                NQN(N, Q, mid + 1, end, K, P);
            if (Overlaps(Q, diff, 0, axis) &&
                FarSideMayContain(N, T, axis, P))
                NQN(N, Q, start, mid - 1, K, P);
        }
    }
}

/*
 * The NearestQuadrantNeighbors function searches the K-d tree
 * in an attempt to find the K quad-nearest neighbors in
 * quadrant Q relative to N.
 * If Q = 0, the funtion computes the K nearest neighbors to N.
 */

static void NearestQuadrantNeighbors(Node * N, int Q, int K)
{
    Node P = { 0 };

    Candidates = 0;
    Radius = INT_MAX;
    NQN(N, Q, 0, Dimension - 1, K, &P);
}
