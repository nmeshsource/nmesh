/* evolve.c */
/* Wolfgang Tichy, 2/2019 */

#include "nmesh.h"
#include "evolve.h"

#define PR 0


/* use evolve and amr global vars */
extern tEvolveGlobals EvolveGlobals[1];
extern tAMR amr[1];


/*************************************************************************/
/* functions to evolve all the mesh with a uniform time step */
/*************************************************************************/

/* Runge-Kutta 4 */
void evolve_RK4_mesh(tMesh *mesh)
{
  tEvoSys *evosys = mesh->evosys;
  double  t = mesh->time;
  double dt = mesh->dt;
  pVLList *u   = evosys->u;
  pVLList *u_p = evosys->u_p;
  pVLList *r   = evosys->rhs;
  pVLList *w   = evosys->w;
  int nrs = 0; //counts how many substep were redone

  TIMER_START;

  pVLList_copy(u_p, u, vlcopy,0);             // u_p = u
  pVLList_copy(w, u, vlcopy,0);               // w = u
  mesh->time = t;
  evolve_setrhs_mesh(mesh, r, w);             // r  = RHS(w, t)
  pVLList_copy(u, w, vlcopy,0); //set u=w in case e.g. atmo in RHS reset w
  pVLList_addto(u, dt/6., r, vladdto,0);      // u += r dt/6

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt/6., 1);

  pVLList_add(w, 1., u_p, dt/2., r, vladd,0); // w  = u_p + r dt/2
  mesh->time = t+0.5*dt;
  evolve_limiter_mesh(mesh, w, 0);
  evolve_setrhs_mesh(mesh, r, w);             // r  = RHS(w, t+dt/2)
  pVLList_addto(u, dt/3., r, vladdto,0);      // u += r dt/3

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt/3., 1);

  pVLList_add(w, 1., u_p, dt/2., r, vladd,0); // w  = u_p + r dt/2
  mesh->time = t+0.5*dt;
  evolve_limiter_mesh(mesh, w, 0);
  evolve_setrhs_mesh(mesh, r, w);             // r  = RHS(w, t+dt/2)
  pVLList_addto(u, dt/3., r, vladdto,0);      // u += r dt/3

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt/3., 1);

  pVLList_add(w, 1., u_p, dt, r, vladd,0);    // w  = u_p + r dt
  mesh->time = t+dt;
  evolve_limiter_mesh(mesh, w, 0);
  evolve_setrhs_mesh(mesh, r, w);             // r  = RHS(w, t+dt)
  pVLList_addto(u, dt/6., r, vladdto,0);      // u += r dt/6

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt/6., 1);

  mesh->time = t+dt;                          // we are now at t+dt

  if(nrs>0) {PRF;printf(": switched troubled elms & redid %d substeps\n",nrs);}

  /* The new u is not limited yet!
     A final evolve_limiter_mesh(mesh, u, 0) is called in evolve_myln */

  TIMER_STOP;
}

/* Euler step */
void evolve_Euler_mesh(tMesh *mesh)
{
  tEvoSys *evosys = mesh->evosys;
  double  t = mesh->time;
  double dt = mesh->dt;
  pVLList *u   = evosys->u;
  pVLList *u_p = evosys->u_p;
  pVLList *r   = evosys->rhs;
  pVLList *w   = evosys->w;
  int nrs = 0; //counts how many substep were redone

  TIMER_START;

  pVLList_copy(u_p, u, vlcopy,0);         // u_p = u
  pVLList_copy(w, u, vlcopy,0);           // w = u
  mesh->time = t;
  evolve_setrhs_mesh(mesh, r, w);         // r  = RHS(w, t)
  pVLList_copy(u, w, vlcopy,0); //set u=w in case e.g. atmo in RHS reset w
  pVLList_addto(u, dt, r, vladdto,0);     // u += r dt

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt, 1);

  mesh->time = t+dt;                      // we are now at t+dt

  if(nrs>0) {PRF;printf(": switched troubled elms & redid %d substeps\n",nrs);}

  /* The new u is not limited yet!
     A final evolve_limiter_mesh(mesh, u, 0) is called in evolve_myln */

  TIMER_STOP;
}

/* third order strong stability preserving Runge-Kutta scheme from
   arXiv:1804.02003v2 .
   Since arXiv:1804.02003v2 does not mention it, mesh->time = t + c_i*dt
   is set using the 1st column of the Butcher tableau for SSPRK3
             c_i   a_{ij}       i,j \in [1,2,3,...]
              /       \
             0   | 0     0     0
             1   | 1     0     0
             1/2 | 1/4   1/4   0
             ----------------------
     b_i ->      | 1/6   1/6   2/3
   in https://en.wikipedia.org/wiki/List_of_Runge%E2%80%93Kutta_methods
*/
void evolve_sspRK3_mesh(tMesh *mesh)
{
  tEvoSys *evosys = mesh->evosys;
  double  t = mesh->time;
  double dt = mesh->dt;
  pVLList *u   = evosys->u;
  pVLList *u_p = evosys->u_p;
  pVLList *r   = evosys->rhs;
  pVLList *w   = evosys->w;
  int nrs = 0; //counts how many substeps were redone

  TIMER_START;

  //tNode *node = node_from_nodename(mesh, "0_366");
  //tPoint pt[] =  {{.node=node, .ijk=17}};
  //if(PR) PRFs(": 0\n");
  //printvarlist_atpoint(pt, ListEntry(u,0), "");
  //printvarlist_atpoint(pt, ListEntry(u,1), "");
  pVLList_copy(u_p, u, vlcopy,0);              // u_p = u
  pVLList_copy(w, u, vlcopy,0);                // w = u
  mesh->time = t;
  evolve_setrhs_mesh(mesh, r, w);              // r  = RHS(w, t)
  pVLList_copy(u, w, vlcopy,0); //set u=w in case e.g. atmo in RHS reset w
  pVLList_addto(u, dt/6., r, vladdto,0);       // u += r dt/6

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt/6., 1);

  pVLList_add(w, 1., u_p, dt, r, vladd,0);     // w  = u_p + r dt
  mesh->time = t+dt;                           // c_2=1 from Butcher tab.
  evolve_limiter_mesh(mesh, w, 0);
  evolve_setrhs_mesh(mesh, r, w);              // r  = RHS(w, t+dt)
  pVLList_addto(u, dt/6., r, vladdto,0);       // u += r dt/6

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt/6., 1);

  pVLList_addto(w, dt, r, vladdto,0);          // w += r dt
  pVLList_add(w, 0.75, u_p, 0.25, w, vladd,0); // w = 0.75*u_p + 0.25*w
  mesh->time = t+0.5*dt;                       // c_3=1/2 from Butcher tab.
  evolve_limiter_mesh(mesh, w, 0);
  evolve_setrhs_mesh(mesh, r, w);              // r  = RHS(w, t+dt/2)
  pVLList_addto(u, dt*2./3., r, vladdto,0);    // u += r dt*2/3

  nrs += evolve_set_trouble_score_redo_substep(mesh,1, dt*2./3., 1);

  mesh->time = t+dt;                           // we are now at t+dt

  if(nrs>0) {PRF;printf(": switched troubled elms & redid %d substeps\n",nrs);}

  /* The new u is not limited yet!
     A final evolve_limiter_mesh(mesh, u, 0) is called in evolve_myln */

  TIMER_STOP;
}

/* Get a score and check if we redo a step. */
int evolve_set_trouble_score_redo_substep(tMesh *mesh, int collect_u_p_data,
                                          double rfac, int limit_w)
{
  int redo_substep = Getv(Par("evolve_redo_troubled"), "substep");
  int redone = 0;

  if(redo_substep)
  {
    #ifdef GLOBAL_TROUBLE_SCORE
    /* get global score after step, and redo step only if trouble */
    if(evolve_set_trouble_score_mesh(mesh, collect_u_p_data)>0) //score after step
    {
      evolve_trouble_redo_u_step_mesh(mesh, rfac, limit_w);
      if(Getb(Par("evolve_trouble_update_dt"))) update_mesh_dt_elm_dt(mesh);
      redone = 1;
    }
    #else
    /* get local score after step, redo step */
    evolve_set_elm_trouble_score_mesh(mesh, collect_u_p_data);
    if(evolve_trouble_redo_u_step_mesh(mesh, rfac, limit_w) > 0) redone = 1;
    #endif
  }

  return redone; // redone=1 if a step was redone locally or globally
}

/* return number of substeps an RK scheme takes */
int evolve_nsubsteps(tMesh *mesh)
{
  /* check evo method */
  int evolve_method = Par("evolve_method");
  if(Getv(evolve_method,      "RK4"))    return 4;
  else if(Getv(evolve_method, "Euler"))  return 1;
  else if(Getv(evolve_method, "sspRK3")) return 3;
  else
    errorexits("unknown value:   evolve_method = %s", Gets(evolve_method));
}

/* Return limit after which we consider switching back to dg. If we check
   for trouble only after full evo step we want to say all is great if the
   trouble score is less than -NOTROUBLES, but if we check after each
   substep it's great if it's less then -NOTROUBLES*evolve_nsubsteps(mesh). */
int evolve_notroubles(tMesh *mesh)
{
  int redo_substep = Getv(Par("evolve_redo_troubled"), "substep");
  if(redo_substep) return NOTROUBLES*evolve_nsubsteps(mesh);
  else             return NOTROUBLES;
}


/*************************************************************************/
/* functions to redo an RK substep */
/*************************************************************************/

/* Redo substep on all elms with elm->dat->info->trbl_score > 0.
   We 1st take prev substep of amount rfac back. Here rfac is e.g. dt/6,
   We limit w only if limit_w=1, before calling RHS. */
int evolve_trouble_redo_u_step_mesh(tMesh *mesh, double rfac, int limit_w)
{
  tEvoSys *evosys = mesh->evosys;
  pVLList *u   = evosys->u;
  pVLList *u_p = evosys->u_p;
  pVLList *r   = evosys->rhs;
  pVLList *w   = evosys->w;
  tRef trbl_ref[1] = {0};
  int nmyemls_redone = 0; //number of elms that were redone on this rank
  int li;

  TIMER_START;

  /* alloc list to store old dg elms */
  tElm **elms_new = checked_calloc(mesh->nmyelm, sizeof(elms_new[0]));

  /* get ref method to go from dg to fv */
  trbl_ref->method = EvolveGlobals->trbl_dg2fv_ref_method;

  /* make u_p, w DATAVARs so that they will be interp'd on p-refine */
  forList(u_p, li)
  {
    VLSetType(ListEntry(u_p,li), DATAVAR);
    VLSetType(ListEntry(w,li), DATAVAR);
  }

  /* Use create_elm_with_n_pt_typ to make some p-refined new elms.
     Do not add anything here that will depend on u_p, w being AUXVAR! */
  formyelms(mesh)
  {
    tElm *elm = MyElm;
    int trb = elm->dat->info->trbl_score;
    if(trb > 0)
    {
      tElm *elm_new;
      int n[3], pt_typ[3];
      int force_sav, scheme;

      // take substep back
      pVLList_addto(u, -rfac, r, vladdto, elm);  // u -= r rfac

      // pick n, pt_typ
      hp_refine_set_n_pt_typ(elm, trbl_ref, n, pt_typ);

      // determine best interp scheme from elm->dat->info->trbl_ref->method
      evolve_InterpToFV_scheme(mesh, trbl_ref, &scheme);

      // 1. set interpolation scheme for local p-refine
      force_sav = elm->dat->info->force_interp_scheme; //backup flag
      elm->dat->info->force_interp_scheme = scheme;    //set elm flag

      // 2. p-refine locally
      elm_new = create_elm_with_n_pt_typ(elm, n, pt_typ);
      // ^-need to keep old elm in case something is pointing to its data
      //   So we just make an extra new elm.

      // 3. restore info->force_interp_scheme in both elms
      elm_new->dat->info->force_interp_scheme = force_sav;
      elm->dat->info->force_interp_scheme = force_sav;

      // remove all ajsurf of old elm
      free_all_vl_ajsurf_only(elm, amr->vlSurfExch);

      // init surfaces in new elm, could use MPIexchange_init(elm_new)
      init_all_vl_surfaces(elm_new, amr->vlSurfExch);

      // set mysurf on new elm, could use MPIexchange_set_localdata(elm_new)
      set_all_vl_mysurf(elm_new, amr->vlSurfExch);

      // Let surfaces in new elm point to nbsurf of old elm.
      surface_copy_nbsurf_pointers(elm, elm_new);

      // Interp nb surfs to adj for our new elm.
      // This needs a critical section because set_all_vl_ajsurf needs the
      // old nb info, which must not be messed up by another thread.
      // In 2f6e01e7 I had this pulled apart into several loops. But I think
      // the critical section approach is more reabable and maybe faster???
      GEN_Pragma(omp critical)
      {
        elm_swap_shallow(elm, elm_new);//new elm is in elm, old elm is in elm_new
        elm_SetDatELMpointer(elm);     //make sure ELMpointer in dat is correct
        elm_SetDatELMpointer(elm_new); //make sure ELMpointer in dat is correct

        // interp nb surfs to adj for our new elm
        set_all_vl_ajsurf(elm, amr->vlSurfExch);

        elm_swap_shallow(elm, elm_new);//new elm is in elm_new, old elm is in elm
        elm_SetDatELMpointer(elm);     //make sure ELMpointer in dat is correct
        elm_SetDatELMpointer(elm_new); //make sure ELMpointer in dat is correct
        // elm is again the old elm. We need this for the next iter of
        // this loop, otherwise set_all_vl_ajsurf gets confused.
        // Below, we insert the new elms!

        /* count how many elms this rank has redone */
        nmyemls_redone++; //incr should be in crit section
      }

      /* NOTE: elm_new->dat now has surfaces, but no indic */

      // init indicators for w in new elm
      init_myindc_for_evosys_u_or_w(elm_new, w);

      // let indicators for w in new elm point to indicators of old elm.
      forList(w, li)
        indic_copy_nbindc_pointers_vl(elm, elm_new, ListEntry(w,li));

      // init & copy indicators for u_p from old elm to new elm
      // forList(u_p, li)
      //  indic_init_copy_all_alloc_nbindc_vl(elm, elm_new, ListEntry(u_p,li));
      //  ^--This gives us the full info about u_p
      /* The approach of keeping u_p indc is unfinished, and didn't work yet.
         Part of the implementation to make it work is in the old 839dcd9. Do:
         git diff 839dcd9 d85da6b
         to see what we would need to do. But the problem is likely with what
         hp_refine_elms_if_rflag does, which is so complicated that I gave up.
         Maybe it changes the order of the nbs??? ...
         For now we just let u_p indc point to indc in old elm (as for w) */
      init_myindc_for_evosys_u_or_w(elm_new, u_p);
      forList(u_p, li)
        indic_copy_nbindc_pointers_vl(elm, elm_new, ListEntry(u_p,li));

      // run RHS funcs again
      if(limit_w) evolve_limiter(elm_new, w, 0);//like evolve_limiter_mesh(mesh, w, 0);
      evolve_setrhs(elm_new, r, w, 0);

      // set u again
      pVLList_addto(u, rfac, r, vladdto, elm_new);  // u += r rfac

      // save elm_new it in elms_new list
      elms_new[MyID] = elm_new;
      // elm is still the old elm. We need this for the next iter of
      // this loop, otherwise set_all_vl_ajsurf gets confused.
      // Below, we insert the new elms!
    }
  }

  /* make u_p, w AUXVAR again: */
  forList(u_p, li)
  {
    VLSetType(ListEntry(u_p,li), AUXVAR);
    VLSetType(ListEntry(w,li), AUXVAR);
  }

  /* now insert all the elms in list elms_new, and free the old elms */
  formyelms(mesh)
  {
    tElm *elm = MyElm;
    tElm *elm2 = elms_new[MyID];
    if(elm2)
    {
      elm_swap_shallow(elm, elm2); //new elm is in elm, old elm is in elm2
      elm_SetDatELMpointer(elm);   //make sure ELMpointer in dat is correct
      elm_SetDatELMpointer(elm2);  //make sure ELMpointer in dat is correct
      update_node_n_pt_typ_free_node_old(elm2); // free old elm2
    }
  }
  /* free list itself */
  free(elms_new);

  // Since all new elms are now already refined we override ref method to
  // PARENT_n, which is a no-op, as far as refinement (and interpolation) is
  // concerned. Then evolve_switch_troubled_nodes_mesh below will not refine
  // again. It will however update nb info. That's why we use PARENT_n and
  // not REF_METH_DONOTHING, which would do nothing at all.
  /* Finally we call p-refine so that nb-info such as fnb gets updated. But
     interp should not happen again since update_node_n_pt_typ (called form
     hp_refine_elms_if_rflag) will notice that n,pt_typ are set already. */
  evolve_switch_troubled_nodes_mesh(mesh, PARENT_n);
  // ^-This calls evolve_init_communication_structs and hp_refine_elms_if_rflag
  //   hp_refine_elms_if_rflag updates nb-info such as fnb.

  TIMER_STOP;
  return nmyemls_redone;
}



/*************************************************************************/
/* NOTE: functions below do not work yet !!! */
/*************************************************************************/

/*************************************************************************/
/* functions to evolve on just one node
   will work only once request_all_vl_surfaces__UNFINISHED and such in
   main/amr/surface.c start working
*/
/*************************************************************************/

/* Runge-Kutta 4 */
void evolve_RK4(tNode *node)
{
  tMesh *mesh = node->pat->mesh;
  tEvoSys *evosys = mesh->evosys;
  double  t = mesh->time;
  double dt = mesh->dt;
  pVLList *u   = evosys->u;
  pVLList *u_p = evosys->u_p;
  pVLList *r   = evosys->rhs;
  pVLList *w   = evosys->w;

  pVLList_copy(u_p, u, vlcopy, node);                  // u_p = u
  node->time = t;
  evolve_setrhs(node, r, u, 1);                        // r  = RHS(u, t)
  pVLList_addto(u, dt/6.0, r, vladdto, node);          // u += r dt/6

  pVLList_add(w, 1., u_p, dt/2., r, vladd, node);      // w  = u_p + r dt/2
  node->time = t+0.5*dt;
  evolve_setrhs(node, r, w, 1);                        // r  = RHS(w, t+dt/2)
  pVLList_addto(u, dt/3., r, vladdto, node);           // u += r dt/3

  pVLList_add(w, 1., u_p, dt/2., r, vladd, node);      // w  = u_p + r dt/2
  node->time = t+0.5*dt;
  evolve_setrhs(node, r, w, 1);                        // r  = RHS(w, t+dt/2)
  pVLList_addto(u, dt/3., r, vladdto, node);           // u += r dt/3

  pVLList_add(w, 1., u_p, dt, r, vladd, node);         // w  = u_p + r dt
  node->time = t+dt;
  evolve_setrhs(node, r, w, 1);                        // r  = RHS(w, t+dt)
  pVLList_addto(u, dt/6., r, vladdto, node);           // u += r dt/6
}

/* Euler step */
void evolve_Euler(tNode *node)
{
  tMesh *mesh = node->pat->mesh;
  tEvoSys *evosys = mesh->evosys;
  double  t = mesh->time;
  double dt = mesh->dt;
  pVLList *u   = evosys->u;
  pVLList *u_p = evosys->u_p;
  pVLList *r   = evosys->rhs;
  //pVLList *w   = evosys->w;

  pVLList_copy(u_p, u, vlcopy, node);              // u_p = u
  node->time = t;
  evolve_setrhs(node, r, u, 1);                    // r  = RHS(u, t)
  pVLList_addto(u, dt, r, vladdto, node);          // u += r dt
}
