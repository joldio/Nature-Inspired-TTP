#include "LKH.h"
#include "Genetic.h"

/*
 * The AddToPopulation function adds the current tour as an individual to
 * the population. The fitness of the individual is set equal to the cost
 * of the tour. The population is kept sorted in increasing fitness order.
 */

void AddToPopulation(GainType Penalty, GainType Cost)
{
    int i, *P;
    Node *N;

    if (!Population) {
        Population = (int **) malloc(MaxPopulationSize * sizeof(int *));
        for (i = 0; i < MaxPopulationSize; i++)
            Population[i] = (int *) malloc((1 + Dimension) * sizeof(int));
        PenaltyFitness =
           (GainType *) malloc(MaxPopulationSize * sizeof(GainType));
        Fitness =
           (GainType *) malloc(MaxPopulationSize * sizeof(GainType));
    }
    for (i = PopulationSize;
         i >= 1 && SmallerFitness(Penalty, Cost, i - 1); i--) {
        PenaltyFitness[i] = PenaltyFitness[i - 1];
        Fitness[i] = Fitness[i - 1];
        P = Population[i];
        Population[i] = Population[i - 1];
        Population[i - 1] = P;
    }
    PenaltyFitness[i] = Penalty;
    Fitness[i] = Cost;
    P = Population[i];
    N = FirstNode;
    i = 1;
    do
        P[i++] = N->Id;
    while ((N = N->Suc) != FirstNode);
    P[0] = P[Dimension];
    PopulationSize++;
}

/*
 * The ApplyCrossover function applies a specified crossover operator to two
 * individuals.
 */

void ApplyCrossover(int i, int j)
{
    int *Pi, *Pj, k;

    Pi = Population[i];
    Pj = Population[j];
    for (k = 1; k <= Dimension; k++) {
        NodeSet[Pi[k - 1]].Suc = &NodeSet[Pi[k]];
        NodeSet[Pj[k - 1]].Next = &NodeSet[Pj[k]];
    }
    if (TraceLevel >= 1)
        printff("Crossover(%d,%d)\n", i + 1, j + 1);
    /* Apply the crossover operator */
    Crossover();
    if (ProblemType == SOP || ProblemType == M1_PDTSP)
        SOP_RepairTour();
    if (ProblemType == PCTSP)
        PCTSP_RepairTour();
}

#define Free(s) { free(s); s = 0; }

/*
 * The FreePopulation function frees the memory space allocated to the
 * population.
 */

void FreePopulation(void)
{
    if (Population) {
        int i;
        for (i = 0; i < MaxPopulationSize; i++)
            Free(Population[i]);
        Free(Population);
        Free(PenaltyFitness);
        Free(Fitness);
    }
    PopulationSize = 0;
}

/*
 * The HasFitness function returns 1 if the population contains an
 * individual with fitness equal to a given tour cost; otherwise 0.
 *
 * Since the population is sorted in fitness order the test may be
 * made by binary search.
 */

int HasFitness(GainType Penalty, GainType Cost)
{
    int Low = 0, High = PopulationSize - 1;
    while (Low < High) {
        int Mid = (Low + High) / 2;
        if (LargerFitness(Penalty, Cost, Mid))
            Low = Mid + 1;
        else
            High = Mid;
    }
    return High >= 0 && PenaltyFitness[High] == Penalty &&
        Fitness[High] == Cost;
}

/*
 * Random01 is an auxiliary function for computing a random double number
 * in the range [0;1).
 */

static double Random01(void)
{
    return ((double) Random()) / INT_MAX;
}

/*
 * The LinearSelection function is used to select an individual with
 * random linear bias towards the best members of the population.
 * The parameter Bias is a number between 1.0 and 2.0.
 *
 * See
 *     Darrell Whitley,
 *     The GENITOR algorithm and selection pressure:
 *     Why rank-based allocation of reproductive trials is best.
 *     Proceedings of the Third International Conference on Genetic Algorithms,
 *     1989.
 */

int LinearSelection(int Size, double Bias)
{
    return (int) (Size *
                  (Bias -
                   sqrt((Bias * Bias - 4 * (Bias - 1) * Random01()))) /
                  2 / (Bias - 1));
}

/*
 * The MergeTourWithIndividual function attempts to find a short tour by
 * merging the current tour with a specified individual of the population.
 */

GainType MergeTourWithIndividual(int i)
{
    int *Pi, k;

    assert(i >= 0 && i < PopulationSize);
    Pi = Population[i];
    for (k = 1; k <= Dimension; k++)
        NodeSet[Pi[k - 1]].Next = &NodeSet[Pi[k]];
    return MergeWithTour();
}

/*
 * The PrintPopulation function prints the cost and gap to optimum for
 * each individual of the population.
 */

void PrintPopulation(void)
{
    int i;
    printff("Population:\n");
    for (i = 0; i < PopulationSize; i++) {
        printff("%3d: ", i + 1);
        if (Penalty)
            printff(GainFormat "_" GainFormat,
                    PenaltyFitness[i], Fitness[i]);
        else
            printff(GainFormat, Fitness[i]);
         if (Optimum != MINUS_INFINITY && Optimum != 0) {
             if (!Penalty || !OptimizePenalty)
                 printff(", Gap = %0.4f%%",
                         100.0 * (Fitness[i] - Optimum) / Optimum);
             else
                 printff(", Gap = %0.4f%%",
                         (ProblemType == MSCTSP ? -1 : 1) *
                         100.0 * (PenaltyFitness[i] - Optimum) / Optimum);
        }
        printff("\n");
    }
}

/*
 * The ReplaceIndividualWithTour function replaces a given individual in
 * the population by an indidual that represents the current tour.
 * The population is kept sorted in increasing fitness order.
 */

void ReplaceIndividualWithTour(int i, GainType Penalty, GainType Cost)
{
    int j, *P;
    Node *N;

    assert(i >= 0 && i < PopulationSize);
    PenaltyFitness[i] = Penalty;
    Fitness[i] = Cost;
    P = Population[i];
    N = FirstNode;
    for (j = 1; j <= Dimension; j++) {
        P[j] = N->Id;
        N = N->Suc;
    }
    P[0] = P[Dimension];
    while (i >= 1 && SmallerFitness(Penalty, Cost, i - 1)) {
        PenaltyFitness[i] = PenaltyFitness[i - 1];
        Fitness[i] = Fitness[i - 1];
        Population[i] = Population[i - 1];
        i--;
    }
    PenaltyFitness[i] = Penalty;
    Fitness[i] = Cost;
    Population[i] = P;
    while (i < PopulationSize - 1 && LargerFitness(Penalty, Cost, i + 1)) {
        PenaltyFitness[i] = PenaltyFitness[i + 1];
        Fitness[i] = Fitness[i + 1];
        Population[i] = Population[i + 1];
        i++;
    }
    PenaltyFitness[i] = Penalty;
    Fitness[i] = Cost;
    Population[i] = P;
}

/*
 * The DistanceToIndividual returns the number of different edges between
 * the tour (given by OldSuc) and individual i.
 */

static int DistanceToIndividual(int i)
{
    int Count = 0, j, *P = Population[i];
    Node *N;

    for (j = 0; j < Dimension; j++) {
        N = &NodeSet[P[j]];
        (N->Next = &NodeSet[P[j + 1]])->Prev = N;
    }
    N = FirstNode;
    do
        if (N->OldSuc != N->Next && N->OldSuc != N->Prev)
            Count++;
    while ((N = N->OldSuc) != FirstNode);
    return Count;
}

/*
 * For problems with more than one salesman (vehicle), a solution can be
 * represented by many tours: the routes may come in any order, and the
 * depot copies may be permuted. The functions below compare solutions
 * instead of tours. Each tour is mapped to a sorted list of canonical
 * edges, in which depot copies are replaced by the depot, and for
 * asymmetric problems (2-node transformation) each real-twin edge (a,b')
 * is replaced by the arc (a,b). The distance between two solutions is the
 * number of canonical edges of one that are not in the other.
 */

static long long *CanonEdges1 = 0, *CanonEdges2 = 0;
static int *CanonTour = 0, CanonSize = 0;

static int CanonicalId(int Id)
{
    if (Id > DimensionSaved)
        Id -= DimensionSaved;
    if (Id > Dim)
        Id = Depot->Id;
    return Id;
}

static int CompareEdges(const void *a, const void *b)
{
    long long x = *(const long long *) a, y = *(const long long *) b;
    return x < y ? -1 : x > y;
}

/* Tour[0..Dimension] is a closed tour (Tour[0] == Tour[Dimension]) */
static int CanonicalEdges(int *Tour, long long *E)
{
    int j, a, b, Count = 0;
    long long Base = (long long) DimensionSaved + 1;

    for (j = 0; j < Dimension; j++) {
        a = Tour[j];
        b = Tour[j + 1];
        if (Dimension != DimensionSaved) {
            /* Asymmetric: only real-twin edges are arcs */
            if ((a <= DimensionSaved) == (b <= DimensionSaved))
                continue;
            if (a > DimensionSaved) {
                int t = a;
                a = b;
                b = t;
            }
            a = CanonicalId(a);
            b = CanonicalId(b);
            if (a == b)
                continue;
        } else {
            a = CanonicalId(a);
            b = CanonicalId(b);
            if (a == b)
                continue;
            if (a > b) {
                int t = a;
                a = b;
                b = t;
            }
        }
        E[Count++] = a * Base + b;
    }
    qsort(E, Count, sizeof(long long), CompareEdges);
    return Count;
}

static void AllocateCanonical(void)
{
    if (CanonSize < Dimension + 1) {
        free(CanonEdges1);
        free(CanonEdges2);
        free(CanonTour);
        CanonSize = Dimension + 1;
        CanonEdges1 = (long long *) malloc(CanonSize * sizeof(long long));
        CanonEdges2 = (long long *) malloc(CanonSize * sizeof(long long));
        CanonTour = (int *) malloc(CanonSize * sizeof(int));
    }
}

/* The number of canonical edges in E1[0..Count1-1] that are not
   in the canonical edges of individual i */
static int CanonicalDistanceToIndividual(long long *E1, int Count1, int i)
{
    int Count2 = CanonicalEdges(Population[i], CanonEdges2), j1, j2, d = 0;

    for (j1 = j2 = 0; j1 < Count1 && j2 < Count2;) {
        if (E1[j1] == CanonEdges2[j2]) {
            j1++;
            j2++;
        } else if (E1[j1] < CanonEdges2[j2]) {
            d++;
            j1++;
        } else
            j2++;
    }
    return d + Count1 - j1;
}

/*
 * The ReplacementIndividual function returns the individual to be
 * replaced with the current tour. The function implements the
 * replacement strategy (CD/RW) proposed in
 *
 *      M. Lozano, F. Herrera, and J. R. Cano,
 *      Replacement strategies to preserve useful diversity in
 *      steady-state genetic algorithms.
 *      Information Sciences 178 (2008) 4421–4433.
 */

int ReplacementIndividual(GainType Penalty, GainType Cost)
{
    int i, j, d, *P;
    int MinDist = INT_MAX, CMin = PopulationSize - 1;
    Node *N = FirstNode;

    if (Salesmen > 1 && Dim < DimensionSaved && Depot) {
        /* Compare solutions, not tours (see CanonicalEdges) */
        int Count1;
        AllocateCanonical();
        j = 0;
        do
            CanonTour[j++] = N->Id;
        while ((N = N->Suc) != FirstNode);
        CanonTour[Dimension] = CanonTour[0];
        Count1 = CanonicalEdges(CanonTour, CanonEdges1);
        for (i = PopulationSize - 1;
             i >= 0 && SmallerFitness(Penalty, Cost, i); i--) {
            if ((d = CanonicalDistanceToIndividual(CanonEdges1, Count1, i))
                < MinDist) {
                CMin = i;
                MinDist = d;
            }
        }
        if (CMin == PopulationSize - 1)
            return CMin;
        Count1 = CanonicalEdges(Population[CMin], CanonEdges1);
        for (i = 0; i < PopulationSize; i++)
            if (i != CMin &&
                CanonicalDistanceToIndividual(CanonEdges1, Count1, i) <=
                MinDist)
                return PopulationSize - 1;
        return CMin;
    }
    while ((N = N->OldSuc = N->Suc) != FirstNode);
    for (i = PopulationSize - 1;
         i >= 0 && SmallerFitness(Penalty, Cost, i); i--) {
        if ((d = DistanceToIndividual(i)) < MinDist) {
            CMin = i;
            MinDist = d;
        }
    }
    if (CMin == PopulationSize - 1)
        return CMin;
    P = Population[CMin];
    for (j = 0; j < Dimension; j++)
        NodeSet[P[j]].OldSuc = &NodeSet[P[j + 1]];
    for (i = 0; i < PopulationSize; i++)
        if (i != CMin && (d = DistanceToIndividual(i)) <= MinDist)
            return PopulationSize - 1;
    return CMin;
}
