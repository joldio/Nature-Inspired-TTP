#ifndef _CLARIST_H
#define _CLARIST_H

typedef struct rec rec;

/*
 * A rec holds the data of a node during a merge of a tour T1 with a tour
 * T2 (see MergeWithTourCLARIST.c):
 *
 *   ID          the number of the node
 *   ptP, ptN    the predecessor and successor in T1
 *   pt2P, pt2N  the predecessor and successor in T2
 *   len, len2   the length of the edge to the successor in T1 and in T2
 *   ptbufP,
 *   ptbufN      the neighbors in the offspring (initially as in T1)
 *   ptbufPsaved,
 *   ptbufNsaved the offspring neighbors of the first merge (T1 merged with
 *               T2), saved while T2 is merged with T1
 *   diftag      -1 for an inner node of a path common to T1 and T2;
 *               otherwise the number of the component containing the node
 *               (0 until it has been tagged)
 *   ptC         for an end node of a common path: the other end node
 *               (NULL for a node on no common path)
 *   pt1C        for the first node of a common path (in T1 order): the
 *               first node of the preceding common path
 *   pt21, pt22  link the entry and exit nodes of a traversal of a component
 *               along T1 (pt21) and along T2 (pt22)
 *   ptCC        links the two end nodes of a common path between two
 *               traversals (the reduced tour)
 *   ptE         links the exit node of a traversal of a group to the entry
 *               node of the next traversal of the same group
 */

struct rec {
    int ID;
    rec *ptP, *ptN, *pt2P, *pt2N;
    rec *ptC, *pt1C, *pt21, *pt22, *ptCC, *ptE;
    rec *ptbufP, *ptbufN, *ptbufPsaved, *ptbufNsaved;
    double len, len2;
    long long diftag;
};

/*
 * Global data of a merge:
 *
 *   vecpttra    the records, indexed by node number
 *   lnkdif[k]   T2 length minus T1 length inside component k
 *   lnkgrp[g]   the sum of lnkdif over the components of group g
 *   grp2[k]     the group of component k; grp2N links the components of a
 *               group in a circular list
 *   difact[k]   1 if component k is selected for replacement
 *   diftst1[g]  1 if group g is valid (its replacement gives a tour);
 *               diftst2 marks the groups tested in a validation round
 *   difnbr      the number of components; difcnt the next component number
 *   totC21      the number of traversals of components in the reduced tour
 *   difnegfnd   1 if a component is shorter in T2 than in T1
 *   ptdeb       the first record of T1
 *   ptdebcom    the first node of a common path
 *   ptdebcom2   the start of the reduced tour
 */
double lnkcnt1, lnkcnt2, totdif, *lnkdif, *lnkgrp;
int *grp2, *grp2N, *difact, *diftst1, *diftst2;
long long difcnt, totC21, difnbr, fusgrp2, idx2, cntC2;
int difnegfnd, stop;
rec *ptdeb, *ptdebcom, *ptdebcom2, *ptdebtog, *pttmp, *vecpttra;

void find_component_extent(rec * ptcur);
void fuse_components(void);
void generate_offspring(void);
int merge_clarist(void);
void reduce_path_tour1(void);
void reduce_path_tour2(void);
void tag_all_components(void);
void tag_one_component(rec * ptcur);
void validate_components(void);
int valid_tour(void);

#endif

