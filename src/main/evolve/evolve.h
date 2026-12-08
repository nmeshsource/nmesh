/* evolve.h */
/* (c) Wolfgang Tichy 2/2019 */
/* header file for coupled evolution systems */

/* use a global trouble score found via MPI_Allreduce */
#define GLOBAL_TROUBLE_SCORE
//it seems slower with: #undef GLOBAL_TROUBLE_SCORE

/* structure that holds global evolve pars */
typedef struct {
  int loadtime;                 /* Par("evolve_loadtime") */
  int trouble_BackInterpScheme; /* Par("evolve_trouble_BackInterpScheme") */
  int trbl_dg2fv_ref_method;    /* DG to FV method, e.g. PARENT_2n_P_UNIFORM */
  int trbl_fv2dg_ref_method;    /* FV to DG method, e.g. PARENT_nO2_P_LGL */
} tEvolveGlobals;


/* evolve.c */
void evolve_setrhs_mesh(tMesh *mesh, pVLList *rhs, pVLList *u);
void evolve_setrhs_PRESURF(tElm *node, pVLList *rhs, pVLList *u);
void evolve_setrhs_VOLRHS(tElm *node, pVLList *rhs, pVLList *u);
void evolve_setrhs_SURFRHS(tElm *node, pVLList *rhs, pVLList *u);
void evolve_setrhs(tElm *elm, pVLList *rhs, pVLList *u, int MPI_exchange);
void evolve_PRELIM(tElm *elm, pVLList *u, int update_evo_troubled);
void evolve_limiter_PRELIM_LIMDATA(tElm *node, pVLList *u);
void evolve_limiter_LIMITER(tElm *node, pVLList *u);
void evolve_limiter(tElm *elm, pVLList *u, int MPI_exchange);
void evolve_setsrc_again_nontroubled_nodes_mesh(tMesh *mesh,
                                                pVLList *rhs, pVLList *u,
                                                int notroubles);
int evolve_set_EvolveGlobals(tMesh *mesh);
int evolve_filter_evosys_mesh(tMesh *mesh);
int EVOLVE_timer_start(tMesh *mesh);
int EVOLVE_timer_stop(tMesh *mesh);
int evolve_output_timers(tMesh *mesh);


/* evosys.c */
int evolve_free_evosys(tMesh *mesh);
int evolve_init_evosys(tMesh *mesh);
void pVLList_print_surfacezones(tMesh *mesh, pVLList *u);
int pVLList_get_surfacezones_unique(tMesh *mesh, pVLList *u);
void pVLList_set_surfacezones(tMesh *mesh, pVLList *u, int zones);
void evolve_request_surfaces(tNode *node, pVLList *u);
void init_myindc_for_evosys_u_or_w(tElm *elm, pVLList *u_or_w);


/* evolve_test.c */
int evolve_test_init(tMesh *mesh);
int evolve_test_analyze(tMesh *mesh);


/* RungeKutta.c */
void evolve_RK4_mesh(tMesh *mesh);
void evolve_Euler_mesh(tMesh *mesh);
void evolve_sspRK3_mesh(tMesh *mesh);
int evolve_set_trouble_score_redo_substep(tMesh *mesh, int collect_u_p_data,
                                          double rfac, int limit_w);
int evolve_notroubles(tMesh *mesh);
int evolve_trouble_redo_u_step_mesh(tMesh *mesh, double rfac, int limit_w);
void evolve_RK4(tNode *node);
void evolve_Euler(tNode *node);


/* trouble.c */
#define NOTROUBLES 11 /* if accum. trouble<=-NOTROUBLES, we switch to dg */
void evolve_set_elm_trouble_score_mesh(tMesh *mesh, int collect_u_p_data);
int evolve_set_trouble_score_mesh(tMesh *mesh, int collect_u_p_data);
int evolve_read_local_trouble_score_mesh(tMesh *mesh);
int evolve_read_trouble_score_mesh(tMesh *mesh);
void evolve_prepare_do_over_mesh(tMesh *mesh);
void evolve_InterpToFV_scheme(tMesh *mesh, tRef *ref, int *scheme);
void evolve_set_trbl_ref_methods(int dg2fv_ref_method, int fv2dg_ref_method);
int evolve_set_trbl_ref_methods_from_par_if_TROUBLE_active(tMesh *mesh);
void evolve_switch_troubled_nodes_mesh(tMesh *mesh, int override_ref_method);
void evolve_switch_nontroubled_nodes_mesh(tMesh *mesh, int notroubles);
void evolve_collect_u_p_data_mesh(tMesh *mesh, pVLList *u_p, int exch_indc);
int trouble_reset_evo_troubled_mesh(tMesh *mesh);
