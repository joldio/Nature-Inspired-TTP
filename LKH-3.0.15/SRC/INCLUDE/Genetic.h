#ifndef _GENETIC_H
#define _GENETIC_H

/*
 * This header specifies the interface for the genetic algorithm part of LKH.
 */

#define SmallerFitness(Penalty, Cost, i)\
    (((Penalty) < PenaltyFitness[i]) ||\
     ((Penalty) == PenaltyFitness[i] && (Cost) < Fitness[i]))

#define LargerFitness(Penalty, Cost, i)\
    (((Penalty) > PenaltyFitness[i]) ||\
     ((Penalty) == PenaltyFitness[i] && (Cost) > Fitness[i]))

typedef void (*CrossoverFunction) (void);

GLOBAL int MaxPopulationSize; /* The maximum size of the population */
GLOBAL int PopulationSize;    /* The current size of the population */
GLOBAL CrossoverFunction Crossover;
GLOBAL int **Population;      /* Array of individuals (solution tours) */
GLOBAL GainType *PenaltyFitness;  /* The fitness (tour penalty) of each
                                     individual */
GLOBAL GainType *Fitness;     /* The fitness (tour cost) of each individual */

void AddToPopulation(GainType Penalty, GainType Cost);
void ApplyCrossover(int i, int j);
void FreePopulation(void);
int HasFitness(GainType Penalty, GainType Cost);
int LinearSelection(int Size, double Bias);
GainType MergeTourWithIndividual(int i);
void PrintPopulation(void);
void ReplaceIndividualWithTour(int i, GainType Penalty, GainType Cost);
int ReplacementIndividual(GainType Penalty, GainType Cost);

void ERXT(void);
void EAXCrossover(void);

extern int EAXChildren; /* Maximum number of EAX offspring per crossover */

#endif
