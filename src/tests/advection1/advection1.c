/* advection1.c */
/* Wolfgang Tichy, 3/2019 */

#include "nmesh.h"
#include "advection1.h"

#define PR 1



/* frequently used pars */
tadvection1 advection1[1];


/* func to init frequently used pars */
int advection1_init_global_pars(tMesh *mesh)
{
  char *advdir = Gets(Par("advection1_direction"));
  sscanf(advdir, "%lg %lg %lg",
         &(advection1->direction[0]),
         &(advection1->direction[1]),
         &(advection1->direction[2]));
  printf("setting: advection1->direction[0] = %g\n", advection1->direction[0]);
  printf("setting: advection1->direction[1] = %g\n", advection1->direction[1]);
  printf("setting: advection1->direction[2] = %g\n", advection1->direction[2]);

  advection1->outerBC_influxes = Getb(Par("advection1_outerBC_influxes"));
  advection1->sin_profile      = Getv(Par("advection1_profile"),"sin");
  advection1->square_profile   = Getv(Par("advection1_profile"),"square");

  advection1->fd_dissfac   = Par("advection1_fd_dissfac");
  advection1->fd_dissorder = Par("advection1_fd_dissorder");

  return 0;
}


/* flux in direction norm */
void advection1_flux1d(tNode *node, int ncons, double *f, double norm[3],
                       double *u)
{
  double *nd = advection1->direction;

  /* flux times norm */
  f[0] = (norm[0]*nd[0] + norm[1]*nd[1] + norm[2]*nd[2]) * u[0];
}

/* eigenvalue in direction norm */
void advection1_eigenval1d(tNode *node, int ncons, double *lam, double norm[3])
{
  double *nd = advection1->direction;

  /* eigenvalue */
  lam[0] = (norm[0]*nd[0] + norm[1]*nd[1] + norm[2]*nd[2]);
}

/* flux and its derivs for adv. eqn: f^i = n^i u */
void advection1_f_df(tNode *node, tVarList *vlu)
{
  int ifx  = advection1->ifx;
  int idivf = advection1->idivf;
  int iu = vlu->index[0];
  double *u = Vard(node, iu);
  double *fx = Vard(node, ifx);
  double *fy = Vard(node, ifx+1);
  double *fz = Vard(node, ifx+2);
  tDerivOpt opt[1] = {0}; /* options for taking derivs */
  int i;

  /* flux at each point */
  forpoints(node, i)
  {
    double u_i = u[i];
    double no[3] = { 1., 0., 0. };
    advection1_flux1d(node,1, &(fx[i]),no, &u_i);
    no[0] = 0;
    no[1] = 1.;
    advection1_flux1d(node,1, &(fy[i]),no, &u_i);
    no[1] = 0.;
    no[2] = 1.;
    advection1_flux1d(node,1, &(fz[i]),no, &u_i);
  }

  /* flux derivs */
  //cart_di_Ui(node, ifx, idivf); /* uses centered fd */
  //opt->lop = -1; /* use one-sided fd with stencil shifted left */
  opt->lop = 0;    /* use centered fd */
  cart_div3Vector(node, ifx, idivf, opt); //opt decides if centered/one-sided
}

/* function that sets fluxes and eigenvals on both sides of a node surface.
   In: vlu. Out: ui,ua, fi,fa, lami,lama */
void advection1_fluxes_pt(tDGinfo *d)
{
  tVarList *vlu = d->vlu;
  tNode *node = d->node;
  tMesh *mesh = node->pat->mesh;
  int *n = node->n;
  int f = d->face;
  int dir = f/2;
  int ijk = Ind_n(d->i,d->j,d->k, n);
  int JK = Ind_n_norm(d->i,d->j,d->k, n, dir);
  int nvars = vlu->n;
  double norm[3];
  int l;

  /* get face normal norm at point ijk */
  node_normal_at_ijk(node, f, ijk, norm);

  /* eigenval in dir norm */
  advection1_eigenval1d(node,nvars, d->lami,norm);
  d->lama[0] = d->lami[0]; // eigenval is same on both sides

  /* loop over evo vars in vlu */
  forvl(vlu, l)
  {
    int vi = Vind(vlu,l);
    double *u = Vard_(node, vi);
    double *uaj = Varaj(node, vi, f);

    /* cons var inside node, and cons var on adjacent side */
    d->ui[l] = u[ijk];
    if(uaj) /* if there is an adjacent domain */
    {
      d->ua[l] = uaj[JK];
    }
    else /* no adjacent u, i.e. we are on outer boundary */
    {
      if(advection1->outerBC_influxes) /* set outer BCs now */
      {
        double *nd = advection1->direction;
        double nx = nd[0];
        double ny = nd[1];
        double nz = nd[2];
        double nmag2 = (nx*nx + ny*ny + nz*nz);
        int ix = Ind("x");
        double *x = Vard_(node, ix);
        double *y = Vard_(node, ix+1);
        double *z = Vard_(node, ix+2);
        double t = node->time;

        /* compute boundary flux terms */
        if(Node_on_BOUND(node, f))
        {
          /* if stuff is coming in */
          if(d->lami[l] < 0.)
          {
            if(advection1->sin_profile)
              d->ua[l] = sin(nx*x[ijk] + ny*y[ijk] + nz*z[ijk] - nmag2*t);
            if(advection1->square_profile)
            {
              double inx, iny;
              if(x[ijk]>=(-0.7 + nx*t) && x[ijk]<=(-0.3 + nx*t)) inx = 1.;
              else                                               inx = 0.;
              if(y[ijk]>=(-0.2 + ny*t) && y[ijk]<=(+0.2 + ny*t)) iny = 1.;
              else                                               iny = 0.;
              d->ua[l] = inx*iny;
            }
          }
        }
      }
      else /* set outer BC later */
      {
        /* simply set adjacent u to zero */
        d->ua[l] = 0.;
      }
    }
  } /* end loop over evo vars */

  /* get inner and adjacent fluxes fi, fa */
  advection1_flux1d(node,nvars, d->fi,norm, d->ui);
  advection1_flux1d(node,nvars, d->fa,norm, d->ua);
}


/* set a BC on outer boundary of each patch */
void advection1_u_BC(tNode *node, tVarList *vlr, tVarList *vlu)
{
  tMesh *mesh = vlu->mesh;
  int ix = Ind("x");
  int ir = vlr->index[0];
  int iu = vlu->index[0];
  double *nd = advection1->direction;
  double nx = nd[0];
  double ny = nd[1];
  double nz = nd[2];
  double nmag2 = (nx*nx + ny*ny + nz*nz);

  /* compute boundary flux terms */
  {
    int *n = node->n;
    double *r = Vard(node, ir);
    double *u = Vard(node, iu);
    double *x = Vard(node, ix);
    double *y = Vard(node, ix+1);
    double *z = Vard(node, ix+2);
    double t = node->time;
    double norm[3];
    int face, dir, p, i,j,k, ijk;

    /* go over each face */
    for(face=0; face<6; face++)
    {
      dir = face/2;
      p = (face%2)*(n[dir] - 1);

      if(Node_on_BOUND(node, face))
        forplaneN(dir, i,j,k, n, p)
        {
          ijk = Ind_n(i,j,k, n);
          node_normal_at_ijk(node, face, ijk, norm);

          /* if stuff is coming in */
          if(norm[0]*nx + norm[1]*ny + norm[2]*nz < 0.)
          {
            if(advection1->sin_profile)
              r[ijk] = -nmag2*cos(nx*x[ijk] + ny*y[ijk] + nz*z[ijk] - nmag2*t);
            if(advection1->square_profile)
              r[ijk] = -u[ijk];
          }
        }
    }
  }
}

/* RHS of: d_t u = - d_i f^i */
int advection1_vol_rhs_u(tNode *node, tEvoVars *evv)
{
  tVarList *vlr = EvoVars_vlr(evv);
  tVarList *vlu = EvoVars_vlu(evv);
  tMesh *mesh = vlu->mesh;
  int idivf = advection1->idivf;
  int ir = vlr->index[0];
  double *r  = Vard(node, ir);
  double *divf = Vard(node, idivf);
  int i;

  /* compute flux */
  advection1_f_df(node, vlu);

  /* RHS at each point */
  forpoints(node, i)
    r[i] = -divf[i];

  //forpoints(node, i) // zero r[i] to test diss terms only
  //  r[i] = 0.;

  //if(node->pt_typ[0] == P_UNIFORM && !(node->dat->info->use_fv))
  //NOTE: ignore node->dat->info->use_fv flag since advection1 has no fv
  if(node->pt_typ[0] == P_UNIFORM)
  {
    //dissipation_add_KO4(node, vlr, vlu, 0.8);
    //dissipation_add_KO_order(node, vlr, vlu, 0.8, 4);
    //dissipation_add_KO_order(node, vlr, vlu, 28, 6);
    //double dfac[] = {0,0.015625,0.015625*2,0.015625*4,0.015625*8};
    //dissipation_add_taperedKO_order_cf(node, vlr, vlu, 64., 6, cf);
    dissipation_add_taperedKO_order(node, vlr, vlu,
                                    Getd(advection1->fd_dissfac),
                                    Geti(advection1->fd_dissorder));
  }

  return 0;
}

/* surface terms in RHS of: d_t u */
int advection1_surf_rhs_u(tNode *node, tEvoVars *evv)
{
  tVarList *vlr = EvoVars_vlr(evv);
  tVarList *vlu = EvoVars_vlu(evv);

  /* get flux terms on surfaces */
  dg_add_surface_fluxes(node, vlr, vlu, NULL,
                        advection1_fluxes_pt, advection1->numflux);
  //if node->dat->info->use_fv=1 dg_add_surface_fluxes does nothing

  /* impose outer BC, if it wasn't done above by advection1_fluxes_pt */
  if(!advection1->outerBC_influxes) advection1_u_BC(node, vlr, vlu);

  return 0;
}


/* set profile in var with index iu */
int advection1_set_profile(tMesh *mesh, int iu)
{
  int ix =  Ind("x");
  double *nd = advection1->direction;
  double nx = nd[0];
  double ny = nd[1];
  double nz = nd[2];
  double nmag2 = (nx*nx + ny*ny + nz*nz);

  //if(PR) PRFs("\n");

  /* profile */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    double *u = Vard(node, iu);
    double *x = Vard(node, ix);
    double *y = Vard(node, ix+1);
    double *z = Vard(node, ix+2);
    double t = mesh->time;
    int i;

    /* profile */
    if(advection1->sin_profile)
      forpoints(node, i)
      {
        u[i] = sin(nx*x[i] + ny*y[i] + nz*z[i] - nmag2*t);
        //u[i] = pow(x[i], 2.);
        //u[i] = i%2; /* saw tooth noise data */
      }
    if(advection1->square_profile)
      forpoints(node, i)
      {
        double inx, iny;
        if(x[i]>=(-0.7 + nx*t) && x[i]<=(-0.3 + nx*t)) inx = 1.;
        else                                           inx = 0.;
        if(y[i]>=(-0.2 + ny*t) && y[i]<=(+0.2 + ny*t)) iny = 1.;
        else                                           iny = 0.;
        u[i] = inx*iny;
      }
  }
  return 0;
}


/* initialize advection1 */
int advection1_init(tMesh *mesh)
{
  int iu  = Ind("advection1_u");
  int ifx = Ind("advection1_fx");
  int idivf = Ind("advection1_divf");
  int iue = Ind("advection1_u_err");
  tVarList *vlu = vlalloc(mesh);
  int numflux = Par("advection1_numflux");
  int limiter = Par("advection1_limiter");
  //double *nd = advection1->direction;
  //double nx = nd[0];
  //double ny = nd[1];
  //double nz = nd[2];
  //double nmag2 = (nx*nx + ny*ny + nz*nz);

  PRF;printf(": dt = %g\n", mesh->dt);

  /* save some global var indices */
  advection1->ifx   = Ind("advection1_fx");
  advection1->idivf = Ind("advection1_divf");

  /* varlist */
  vlpush(vlu, iu);

  /* enable all needed vars */
  enablevar(mesh, iu);
  enablevar(mesh, ifx);
  enablevar(mesh, idivf);
  enablevar(mesh, iue);

  /* set initial profile, e.g. at t=0: set u=sin(x) */
  advection1_set_profile(mesh, iu);

//write_vl(mesh->lns->node, vlu, 1,11,12);
//exit(88);

  /* register u and its RHS with evolve */
  evolve_register_vl(vlu);
  evolve_SetFun(VOLRHS,  advection1_vol_rhs_u,  vlu);
  evolve_SetFun(SURFRHS, advection1_surf_rhs_u, vlu);
  if(Getv(limiter, "MRS"))
  {
    evolve_SetFun(LIMDATA, limdata_MRS_evv, vlu);
    evolve_SetFun(LIMITER, limiter_MRS_evv, vlu);
  }
  else if(Getv(limiter, "minmodB"))
  {
    evolve_SetFun(LIMDATA, limdata_c000_100_010_001_evv, vlu);
    evolve_SetFun(LIMITER, limiter_minmodB_evv, vlu);
  }
  evolve_print_evosys(mesh);

  /* choose numerical flux */
  if(Getv(numflux, "LLF"))
    advection1->numflux = numflux1d_LLF;
  else
    advection1->numflux = numflux1d_upwind;

  /* test */
  /*
  init_all_myln_myindc_for_vl(mesh, vlu, 3);
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    limdata_MRS(node, vlu);
  }
  request_all_myln_indc_exchange_for_vl(mesh, vlu);

  get_all_myln_indc_for_vl(mesh, vlu);
  formylnodes(mesh)
  {
    //tNode *node = MyLnode;
    //limiter_MRS(node, vlu);
    //limiter_minmodB(node, vlu);
  }

  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printvar_innode(node, iu);
    printvar_indc(node, iu);
  }

  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    limiter_MRS(node, vlu);
  }

  free_all_myln_indc_for_vl(mesh, vlu);

  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printvar_innode(node, iu);
    printvar_indc(node, iu);
  }
  */
  //exit(9);

  return 0;
} 

/* calculate errors in u */
int advection1_analyze(tMesh *mesh)
{
  int iu  = Ind("advection1_u");
  int iue = Ind("advection1_u_err");

  if(PR) PRFs("\n");

  /* set correct profile in advection1_u_err */
  advection1_set_profile(mesh, iue);

  /*  compute errors: u_err = u - u_correct */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    double *u  = Vard(node, iu);
    double *ue = Vard(node, iue);
    int i;

    forpoints(node, i)
      ue[i] = u[i]- ue[i];
  }
  return 0;
}


/* refine if diff between min and max is above threshold */
int advection1_refine(tMesh *mesh)
{
  int iu  = Ind("advection1_u");
  double rft  = 0.5;
  double urft = 0.1;
  tRef ref[1];
  ref->method = PARENT_n;

  if(PR) PRFs("\n");

  /* set rflag based on refinement criterion */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    //double *u  = Vard(node, iu);
    tArray *uA = VarA(node, iu);
    int imin, imax;
    double min = min_array(uA, &imin);
    double max = max_array(uA, &imax);

    /* should we refine, unrefine, or do nothing */
    if(max-min>rft)       node->rflag = ref->method;
    else if(max-min<urft) node->rflag = -ref->method;
    else                  node->rflag = 0;

    ///* find parent and unset rflag if it exists */
    //parent = node->parent;
    //if(parent) parent->rflag = 0;

    /* do not allow unrefine if we are already at the root node level */
    if(node->rflag<0 && Node_l(node)<1) node->rflag = 0;

    if(node->rflag>0 && Node_l(node)>=4) node->rflag = 0;
    //node->rflag = 0;

    if(0 && node->rflag<0)
    {
      char s[100];
      printf("%s min=%g max=%g rflag=%d\n",
      nodename(node,s,99), min, max, node->rflag);
    }
  }

  /* unrefine where needed */
  remove_elms_if_rflag(mesh, ref);
  update_mesh_myln_node_nid(mesh);

  /* refine where needed */
  hrefine_elms_if_rflag(mesh, ref);
  update_mesh_myln_node_nid(mesh);

  return 0;
}
