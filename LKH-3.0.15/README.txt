LKH is an implementation of the Lin-Kernighan traveling salesman heuristic.

The code is distributed for research use. The author reserves all rights to 
the code.


INSTRUCTIONS FOR INSTALLATION: (Version 3.0.15 - November 2026)
-----------------------------

The software is available in gzipped tar format:

	LKH-3.0.15.tgz (approximately 2.3 MB)

Download the software and execute the following UNIX commands:

  	tar xvfz LKH-3.0.15.tgz
   	cd LKH-3.0.15
	make

An executable file called LKH will now be available in the directory LKH-3.0.14.

To test the installation, run the program by typing ./LKH pr2392.par and 
then press return. The program should now solve a TSP instance with 2392 nodes.

To test the installation on an mTSP problem, type ./LKH whizzkids96.par and
then press return.

The default tour representation uses a two-level tree. 
To use a three-level tree representation instead, compile the source code 
with the compiler option

	-DTHREE_LEVEL_TREE

Just edit the first line in SRC/Makefile and execute the commands

	make clean
	make

CHANGES IN VERSION 3.0.15:
-------------------------

Tours may now be recombined by Edge Assembly Crossover (EAX). This is the
new default:

    RECOMBINATION = { IPT | GPX2 | CLARIST | EAX } [ PENALTY | COST ]

    EAX: the tours are first merged by CLARIST; then offspring are generated
    by EAX, and the best one replaces the merged tour if it is better.
    PENALTY makes the recombination compare (penalty, cost) lexicographically
    for problems with a penalty function; COST compares cost only.
    Default: EAX PENALTY

EAX may be selected as crossover:

    CROSSOVER = { ERXT | EAX [ <integer> ] }

    The integer is the maximum number of offspring per crossover
    (default: 30).
    Default: ERXT

New keyword:

    LEARNED_CANDIDATE_RUNS = <runs> [ <trials> ]

    Short learning runs before the ordinary runs; the edges of their final
    tours are added permanently to the candidate sets.
    Default: 5 100 for problems with a penalty function, unless an
    INITIAL_TOUR_FILE is given; 0 otherwise.

CLARIST uses a refined component selection for problems without a penalty
function (a merge is never worse than before).

Faster special moves (MOVE_TYPE = 5 SPECIAL). For symmetric problems, the
special 4-opt move tries more alternatives.

For problems with more than one salesman, the genetic algorithm now measures
the distance between individuals as the distance between solutions, not
between tours (the order of the routes does not count).

SALESMEN >= DIMENSION is now accepted when MTSP_MIN_SIZE = 0.

Faster penalty functions for OP, TOP and PTP.

For the TSP, a cost matrix is now only computed for the distance types GEO,
GEOM, GEO_MEEUS, GEOM_MEEUS and ATT (as before, only for at most 20000 nodes).
For the other distance types, LKH is faster and uses far less memory without
a cost matrix. The other problem types are not affected.

Hamiltonian path problems (TYPE : HPP) now work, whether the graph is given
by an EDGE_DATA_SECTION, or the distances by coordinates or an
EDGE_WEIGHT_SECTION. Tour files contain the path.

For HCP, and for HPP given by an EDGE_DATA_SECTION, a tour of cost 0 is
optimal. If no OPTIMUM is given, a run now stops when such a tour is found.

The K-MEANS and K-CENTER tour partitionings are much faster on large
instances (10-20 times faster on pla85900 with SUBPROBLEM_SIZE = 100).
The partitions are unchanged.

A PRECISION that would make transformed distances exceed the range of int
is now reported as an error.

Bug fixes, among them a crash with POPMUSIC candidate sets when long chains
of fixed or common edges are present.

CHANGES IN VERSION 3.0.14:
-------------------------

Added code for solving

the Orienteering Problem (OP),
the Team Orienteering Problem (TOP),
the Traveling Salesman with Multiple Drones (TSP-mD) 
(PROBLEM_TYPE = TSPMD; new keywords: DRONES, ENDURANCE),
the Open k-Traveling Salesman Problem (O-k-TSP)
(PROBLEM_TYPE = OKSTP), and
the Profitable Tour Problem (PTP); new keyword: ALPHA

EAX may be selected as crossover:

    CROSSOVER = { ERXT | EAX }

The RECOMBINATION keyword may be followed by PENALTY or COST:


CHANGES IN VERSION 3.0.13:
-------------------------

Added code for solving
the maximum scattered colored traveling salesman problem (MSCTSP),
the precedence-constrained colored traveling salesman problem (PCTSP),
and the constrained asymmetric traveling salesman path problem (CATSPP).

CHANGES IN VERSION 3.0.12:
-------------------------

Added code for solving 
the general colored traveling salesman problem (GCTSP) and
the capacitated colored traveling salesman problem (CCCTSP).

CHANGES IN VERSION 3.0.11:
-------------------------

Added code for solving the clustered vehicle routing problem (CluVRP).

CHANGES IN VERSION 3.0.10:
-------------------------

Added code for solving 
the bounded multiple traveling salesman problem (BMTSP), 
the colored balanced traveling salesman problem (CBTSP), 
the colored bottleneck traveling salesman problem (CBnTSP),
the homogeneous probability traveling salesman problem (PTSP), and
the traveling salesman problem with d-relaxed priority rule (TSP-d).

New keyword: PROBABILITY.

CHANGES IN VERSION 3.0.9:
-------------------------

Added code for solving the k-traveling salesman problem (kTSP).
New keyword: K.


CHANGES IN VERSION 3.0.8:
-------------------------

Tours may now be recombined by Xavier Clarist's recombination (CLARIST).

CLARIST recombination is used by giving the following specification in the parameter file

RECOMBINATION = CLARIST


CHANGES IN LKH-3.0.7:
--------------------–

Added code for solving the asymmetric distance-constrained vehicle
routing problem (ADCVRP).


CHANGES IN LKH-3.0.6:
---------------------

Added code for solving the Steiner traveling salesman problem (STTSP). 
New keyword

    REQUIRED_NODES_SECTION


CHANGES IN LKH-3.0.5:
---------------------

Added code for solving the open close multiple traveling salesman problem (OCMTSP). 
New keyword

    EXTERNAL_SALESMEN


CHANGES IN LKH-3.0.4:
---------------------

Added code for solving the colored traveling saleman problem (CTSP). 
The node coloring is described in a

    CTSP_SET_SECTION

New initial tour algorithm: CTSP

Added code solving the minimum latency problem (MLP).


CHANGES IN VERSION 3.0.3:
-------------------------

Candidate sets may now be created by means of POPMUSIC by giving the following
specification in the parameter file for LKH:

	CANDIDATE_SET_TYPE = POPMUSIC

The value of the parameter MAX_CANDIDATES is used to trim the candidate set.
There are, however, some other POPMUSIC related parameters. If not specified,
they will take their default values. These parameters are:

    POPMUSIC_SAMPLE_SIZE = <int>  
    Sample size.
    Default: 10.

    POPMUSIC_SOLUTIONS = <int> 
    Number of solutions to generate.
    Default: 50.

    POPMUSIC_MAX_NEIGHBORS = <int>
    Maximum number of nearest neighbors used as candidates in iterated 3-opt for
    POPMUSIC.
    Default: 5.

    POPMUSIC_TRIALS = <int>
    Number of trials used in iterated 3-opt for POPMUSIC. 
    If the value is zero, the number of trials is the size of the subpath
    to be optimized.
    Default: 1.

    POPMUSIC_INITIAL_TOUR = { YES | NO }
    Specifies whether the first generated POPMUSIC tour is used as
    initial tour for Lin-Kernighan.
    Default: NO.


CHANGES IN VERSION 3.0.2:
-------------------------

Tours may now be recombined by GPX2 (Generalized Partition Crossover 2) 
instead of IPT (Iterative Partial Transcription). 

GPX2 is used by giving the following specification in the parameter file:

	RECOMBINATION = GPX2

The possible settings are:

	RECOMBINATION = { IPT | GPX2 } 

IPT is default.

	
CHANGES IN VERSION 3.0.1:
-------------------------

    New problem type: TSPDL (traveling salesman with draft limits)


NEW IN VERSION 3.0:
-------------------
	
New parameter keywords:

	BWTSP = <integer> <integer> [ <integer> ]
	DEPOT = <integer>
	MAKESPAN = { YES | NO }	MTSP_MIN_SIZE = <integer>
	MTSP_MAX_SIZE = <integer>
	MTSP_OBJECTIVE = [ MINMAX | MINMAX_SIZE | MINSUM ]
	MTSP_RESULT_FILE = <string>
	SINTEF_RESULT_FILE = <string>
	SALESMEN = <integer>
	SCALE = <integer>
	VEHICLES : <integer>

	New initial tour algorithms:
	CVRPR
	MTSP
	SOP 

New TSPLIB format keywords:

The specification part: 

	CAPACITY : <integer>
	DEMAND_DIMENSION : <integer>
	DISTANCE : <real>
	GRID_SIZE : <real>
	RISK_THRESHOLD : <integer>
	SALESMEN : <integer>
	SCALE : <integer> 
	SERVICE_TIME_SECTION 
	VEHICLES : <integer>

	New edge weight types:	
	EXACT_2D
	EXACT_3D 
	FLOOR_2D
	FLOOR_3D
	TOR_2D
	TOR_3D 

The data part: 

	BACKHAUL_SECTION
	DEMAND_SECTION
	DEPOT_SECTION
	PICKUP_AND_DELIVERY_SECTION
	TIME_WINDOW_SECTION
