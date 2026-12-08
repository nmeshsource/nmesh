/* misc.c */
/* Wolfgang Tichy, 1/2019 */

#include "nmesh.h"
#include "misc.h"

#define PR 1


/* global pars for amr */
extern tAMR amr[1];


double test_func(double x, double y, double z)
{
  //return (x+0.1)*(y-0.2)*(z+0.3) + (x-0.1) + (y+0.2) + (z-0.3); // linear
  return pow(x-0.1, 4) + pow(y+0.2, 3) + pow(z-0.3, 2);
}


double test_func2(double x[3], int lmax[3], int n[3])
{
  int d, l;
  double sum[] = { 0.,0.,0. };

  for(d=0; d<3; d++)
    for(l=0; l<=lmax[d]; l++)
    {
      sum[d] += (d+1. + 0.001*(d+1)*l)*exp(-l)*basis_normLegendreP(l, x[d], n[d]);
    }

  return sum[0] * sum[1] * sum[2];
  return sum[0] + sum[1] + sum[2];
}


/* try some things */
int misc_test(tMesh *mesh)
{
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");

  prdivider(0);
  PRF;printf(": Starting misc. tests.\n");
  enablevar(mesh, ui);
  enablevar(mesh, vi);

  formylnodes(mesh)
  {
    int ijk;
    tNode *node = MyLnode;
    tArray *ua = VarA(node, ui);
    int dir;
    double *Xb[3];

    for(dir=0; dir<3; dir++) Xb[dir] = node_Xb(node,dir)->d;

    /* set u to func test_func at grid points */
    forarray(ua, ijk)
    {
      int k = kOfInd_n(ijk, ua->n);
      int j = jOfInd_n_k(ijk, ua->n, k);
      int i = iOfInd_n_jk(ijk, ua->n, j,k);
      double x = Xb[0][i];
      double y = Xb[1][j];
      double z = Xb[2][k];

      ua->d[ijk] = test_func(x,y,z);
    }
  }

  test_point_interpolation(mesh);
  test_point_finders(mesh);
  test_parent_child_interpolation(mesh);
  test_indc(mesh);
  test_node_av(mesh);
  test_ajsurf(mesh);
  test_0doutput(mesh);
  test_Jacobian(mesh);
  test_filter(mesh, 1);
  test_filter(mesh, 0);

  return 0;
}


/* interpolate to a few points */
int test_point_interpolation(tMesh *mesh)
{
  tNode *nd;
  tNode *nd1;
  int n2, npts;
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");
  int dir, p, i,j,k;
  double *Xb[] = { NULL, NULL, NULL };
  double X[3], Cb[2];
  double f, interp, diff;
  tArray *coef, *Xp[3], *Cp[2], *Ip, *Interp;
  char str[1000];
  int n_new[3], n_ori[3];
  int p_ori[3];
  int p_uni[] = {P_UNIFORM,P_UNIFORM,P_UNIFORM};
  int p_lgl[] = {P_LGL,P_LGL,P_LGL};

  prdivider(0);
  PRF;printf(": Starting misc. tests.\n");
  nd = Lnode_myid(mesh, mesh->nmyelm-1); /* my last node??? */
  for(dir=0; dir<3; dir++) Xb[dir] = node_Xb(nd,dir)->d;

  /* print var in one node */
  nd = Lnode_myid(mesh, 0); /* my first node */
  printarray(node_Xb(nd,2));
  printarray(node_WL(nd,2));
  n2 = nd->n[2];
  f = Lagrange_of_x(n2/2, 0., n2, node_Xb(nd,2)->d, node_WL(nd,2)->d);
  printf("Lagrange_of_x at Zb=0: f=%g\n", f);
  printelm(nd);
  printvar_innode(nd, ui);

  /* print basis funcs */
  printf("basis_pw_const:\n");
  for(i=0; i<5; i++)
  {
    double xp[] = { -1., -0.5, 0., 0.5, 1. };
    double x;

    printf("%d:", i);
    for(x=-1.25; x<=1.25; x+=0.25)
    {
      f = basis_pw_const(i, x, 5, xp, NULL);
      printf("  %g: %g", x, f);
    }
    printf("\n");
  }
  printf("basis_pw_linear:\n");
  for(i=0; i<5; i++)
  {
    double xp[] = { -1., -0.5, 0., 0.5, 1. };
    double x;

    printf("%d:", i);
    for(x=-1.25; x<=1.25; x+=0.25)
    {
      f = basis_pw_linear(i, x, 5, xp, NULL);
      printf("  %g: %g", x, f);
    }
    printf("\n");
  }
  printf("basis_pw_parab:\n");
  for(i=0; i<5; i++)
  {
    double xp[] = { -1., -0.5, 0., 0.5, 1. };
    double x;

    printf("%d:", i);
    for(x=-1.25; x<=1.25; x+=0.25)
    {
      f = basis_pw_parab(i, x, 5, xp, NULL);
      printf("  %g: %g", x, f);
    }
    printf("\n");
  }

  /* save n pt_typ of node nd, and then switch to P_UNIFORM */
  for(dir=0; dir<3; dir++) p_ori[dir] = nd->pt_typ[dir];
  printf("set pt_typ to P_UNIFORM\n");
  //errorexit("It is not allowed to directly call update_node_n_pt_typ. "
  //          "Rather call hp_refine_elms_if_rflag !!!");
  update_node_n_pt_typ(nd, nd->n, p_uni);

  /* set and then interp var vi in X[0] */
  forijk(i,j,k, nd->n) Vard(nd, vi)[Ind_n(i,j,k, nd->n)] = i*i;
  X[1]=0.8;
  X[2]=0.7;
  printf("3d interp. in X[0] with Lagrange_of_x, basis_pw_linear, "
         "basis_pw_const:\n");
  for(X[0]=-1.125; X[0]<=1.125; X[0]+=0.125)
  {
    printf("X[0]=%+.3f ", X[0]);
    interp = basis_array_interp(nd, VarA(nd, vi), X, Lagrange_of_x);
    printf(" Lag=%+.4f ", interp);
    interp = basis_array_interp(nd, VarA(nd, vi), X, basis_pw_parab);
    printf(" prb=%+.4f ", interp);
    interp = basis_array_interp(nd, VarA(nd, vi), X, basis_pw_linear);
    printf(" lin=%+.3f ", interp);
    interp = basis_array_interp(nd, VarA(nd, vi), X, basis_pw_const);
    printf(" con=%+.2f\n", interp);
  }

  printf("3d interp. in X[0] with interp_to_Xb0:\n");
  npts = 6;
  for(X[0]=-1.125; X[0]<=1.125; X[0]+=0.125)
  //X[0]=+1.125;
  //X[0]=-0.75;
  {
    int np[] = {npts,npts,npts};
    printf("X[0]=%+.3f ", X[0]);
    interp = interp_to_Xb0(nd, VarA(nd, vi), X, np, INTERP_LAGRANGE, 1.);
    printf(" Lag6=%+.4f ", interp);
    interp = interp_to_Xb0(nd, VarA(nd, vi), X, np, INTERP_WENO, 1.);
    printf(" WENO6=%+.4f ", interp);
    for(k=0; k<3; k++) np[k] = 4;
    interp = interp_to_Xb0(nd, VarA(nd, vi), X, np, INTERP_WENO, 1.);
    printf(" WENO4=%+.4f ", interp);
    for(k=0; k<3; k++) np[k] = 3;
    interp = interp_to_Xb0(nd, VarA(nd, vi), X, np, INTERP_WENO, 1.);
    printf(" WENO3=%+.4f ", interp);
    printf("\n");
  }

  prdivider(0);
  PRF;printf(": 2d interp. in plane with interp2d_toIpoints:\n");
  Ip     = alloc_array1d(5);
  Interp = alloc_array1d(5);  // used to store interp vals
  Cp[0] = alloc_array1d(5);
  Cp[1] = alloc_array1d(5);
  Xp[0] = alloc_array1d(5);
  Xp[1] = alloc_array1d(5);
  Xp[2] = alloc_array1d(5);

  /* 4 points, with hole at index 2*/
  Cp[0]->d[0] = -0.98;  Cp[1]->d[0] = -0.97;  Ip->i[0] = 0;
  Cp[0]->d[1] = -0.71;  Cp[1]->d[1] = -0.63;  Ip->i[1] = 1;
                                              Ip->i[2] = -1;
  Cp[0]->d[3] = -0.33;  Cp[1]->d[3] = -0.27;  Ip->i[3] = 3;
  Cp[0]->d[4] = +0.18;  Cp[1]->d[4] = +0.17;  Ip->i[4] = 4;

  printf("Interp var u\n");
  printvar_innode(nd, ui);
  printf("to points\n");
  printarray(Cp[0]);
  printarray(Cp[1]);

  /* interp for these 4 points from var u in dir,p */
  dir = 0;
  p = (n2>1);
  printf("--- dir=%d  p=%d ---\n", dir, p);

  //basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
  //                         Lagrange_of_x); //basis_pw_linear
  //printf("Lagrange_of_x Interp");
  //printarray(Interp);

  //basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
  //                         basis_pw_const);
  //printf("basis_pw_const Interp");
  //printarray(Interp);

  basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
                           basis_pw_linear);
  printf("basis_pw_linear Interp");
  printarray(Interp);

  npts = 2;
  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_LAGRANGE,1., Interp);
  printf("INTERP_LAGRANGE 2 Interp");
  printarray(Interp);

  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_WENO,1., Interp);
  printf("INTERP_WENO 2 Interp");
  printarray(Interp);

  basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
                           basis_pw_parab);
  printf("basis_pw_parab Interp");
  printarray(Interp);

  npts = 3;
  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_LAGRANGE,1., Interp);
  printf("INTERP_LAGRANGE 3 Interp");
  printarray(Interp);

  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_WENO,1., Interp);
  printf("INTERP_WENO 3 Interp");
  printarray(Interp);

  /*{
    int np[] = {1,npts,npts};
    // this uses 3d interp but X=-0.5 where plane p=1 is located
    forarray(Xp[0], k) Arrd(Xp[0])[k] = -0.5;
    copy_array_data(Cp[0], Xp[1]);
    copy_array_data(Cp[1], Xp[2]);
    interpolate_toIpoints(nd, VarA(nd, ui), Xp,Ip,
                          np, INTERP_LAGRANGE,1., Interp);
    printf("3d interpolate_toIpoints INTERP_LAGRANGE Interp");
    printarray(Interp);

    //interp_toIpoints(nd, VarA(nd, ui), Xp,Ip,
    //                 npts, INTERP_LAGRANGE,1., Interp);
    //printf("3d interp_toIpoints INTERP_LAGRANGE Interp");
    //printarray(Interp);
  }*/

  /* interp for 4 points from var u in dir,p */
  dir = 1;
  p = (n2>1);
  printf("--- dir=%d  p=%d ---\n", dir, p);

  basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
                           basis_pw_linear);
  printf("basis_pw_linear Interp");
  printarray(Interp);

  npts = 2;
  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_LAGRANGE,1., Interp);
  printf("INTERP_LAGRANGE 2 Interp");
  printarray(Interp);

  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_WENO,1., Interp);
  printf("INTERP_WENO 2 Interp");
  printarray(Interp);

  basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
                           basis_pw_parab);
  printf("basis_pw_parab Interp");
  printarray(Interp);

  npts = 3;
  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_LAGRANGE,1., Interp);
  printf("INTERP_LAGRANGE 3 Interp");
  printarray(Interp);

  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_WENO,1., Interp);
  printf("INTERP_WENO 3 Interp");
  printarray(Interp);

  /* interp for 4 points from var u in dir,p */
  dir = 2;
  p = (n2>1);
  printf("--- dir=%d  p=%d ---\n", dir, p);

  basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
                           basis_pw_linear);
  printf("basis_pw_linear Interp");
  printarray(Interp);

  npts = 2;
  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_LAGRANGE,1., Interp);
  printf("INTERP_LAGRANGE 2 Interp");
  printarray(Interp);

  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_WENO,1., Interp);
  printf("INTERP_WENO 2 Interp");
  printarray(Interp);

  basis_interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip, Interp,
                           basis_pw_parab);
  printf("basis_pw_parab Interp");
  printarray(Interp);

  npts = 3;
  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_LAGRANGE,1., Interp);
  printf("INTERP_LAGRANGE 3 Interp");
  printarray(Interp);

  interp2d_toIpoints(nd, VarA(nd, ui), dir,p, Cp,Ip,
                     npts, INTERP_WENO,1., Interp);
  printf("INTERP_WENO 3 Interp");
  printarray(Interp);

  /* done with interp2d_toIpoints tests so free arrays */
  free_array(Xp[0]);
  free_array(Xp[1]);
  free_array(Xp[2]);
  free_array(Cp[0]);
  free_array(Cp[1]);
  free_array(Interp);
  free_array(Ip);
  //exit(88);

  /* reset nd->pt_typ */
  printf("reset pt_typ\n");
  //errorexit("It is not allowed to directly call update_node_n_pt_typ. "
  //          "Rather call hp_refine_elms_if_rflag !!!");
  update_node_n_pt_typ(nd, nd->n, p_ori);
  printf("\n");

  /* interpolate in 2 ways */
  /* get coeffs for interp. using basis, i.e. Legendre poly */
  coef = alloc_array(VarA(nd, ui)->n); /* space for coeffs */
  basis_array_analysis3(nd,  VarA(nd, ui), coef);
  basis_array_synthesis3(nd, VarA(nd, vi), coef);
  printvar_innode(nd, vi);
  printarray(coef);

  PRF;printf(": 3d interp. at 2 points:\n");
  X[0]=0.9;
  X[1]=0.8;
  X[2]=0.7;
  f = test_func(X[0],X[1],X[2]);
  printf("  with Lagrange and Legendre:\n");
  interp = basis_array_interp(nd, VarA(nd, ui), X, Lagrange_of_x);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  interp = basis_array_interpolate(nd, coef, X);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  printf("  with interp_to_Xb0 npts=6:\n");
  npts = 6;
  interp = interp_to_Xb0(nd, VarA(nd, ui), X, (int[]){npts,npts,npts},
                         INTERP_LAGRANGE, 1.);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  //interp = interp_to_Xb0(nd, VarA(nd, ui), X, (int[]){npts,npts,npts},
  //                       INTERP_WENO, 1.);
  //printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  //errorexit("INTERP_WENO works only on uniform grids!!!");

  X[0]=-0.134;
  X[1]=-0.457;
  X[2]=+0.666;
  f = test_func(X[0],X[1],X[2]);
  printf("  with Lagrange and Legendre:\n");
  interp = basis_array_interp(nd, VarA(nd, ui), X, Lagrange_of_x);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  interp = basis_array_interpolate(nd, coef, X);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  printf("  with interp_to_Xb0 npts=4:\n");
  npts = 4;
  interp = interp_to_Xb0(nd, VarA(nd, ui), X, (int[]){npts,npts,npts},
                         INTERP_LAGRANGE, 1.);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  //interp = interp_to_Xb0(nd, VarA(nd, ui), X, (int[]){npts,npts,npts},
  //                       INTERP_WENO, 1.);
  //printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  //errorexit("INTERP_WENO works only on uniform grids!!!");

  printf("3d interp. at last point with basis_pw_linear and basis_pw_const:\n");
  interp = basis_array_interp(nd, VarA(nd, ui), X, basis_pw_linear);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);
  interp = basis_array_interp(nd, VarA(nd, ui), X, basis_pw_const);
  printf("(%g,%g,%g) -> f=%g interp-f=%g\n", X[0],X[1],X[2], f, interp-f);

  PRF;printf(": 2d interp. in 3 dir. with Lagrange:\n");
  dir = 0;
  p = (n2>1);
  Cb[0] = X[1];
  Cb[1] = X[2];
  f = test_func(Xb[0][p],X[1],X[2]);
  interp = basis_array_interp2d(nd, VarA(nd, ui), dir,p, Cb, Lagrange_of_x);
  printf("%d %d: (%g,%g) -> f=%g interp-f=%g\n", dir,p, X[1],X[2], f, interp-f);

  dir = 1;
  p = (n2>1);
  Cb[0] = X[0];
  Cb[1] = X[2];
  f = test_func(X[0],Xb[1][p],X[2]);
  interp = basis_array_interp2d(nd, VarA(nd, ui), dir,p, Cb, Lagrange_of_x);
  printf("%d %d: (%g,%g) -> f=%g interp-f=%g\n", dir,p, X[0],X[2], f, interp-f);

  dir = 2;
  p = (n2>1);
  Cb[0] = X[0];
  Cb[1] = X[1];
  f = test_func(X[0],X[1],Xb[2][p]);
  interp = basis_array_interp2d(nd, VarA(nd, ui), dir,p, Cb, Lagrange_of_x);
  printf("%d %d: (%g,%g) -> f=%g interp-f=%g\n", dir,p, X[0],X[1], f, interp-f);

  PRF;printf(": 2d interp. in 3 dir. with basis_pw_linear:\n");
  dir = 0;
  p = (n2>1);
  Cb[0] = X[1];
  Cb[1] = X[2];
  f = test_func(Xb[0][p],X[1],X[2]);
  interp = basis_array_interp2d(nd, VarA(nd, ui), dir,p, Cb, basis_pw_linear);
  printf("%d %d: (%g,%g) -> f=%g interp-f=%g\n", dir,p, X[1],X[2], f, interp-f);

  dir = 1;
  p = (n2>1);
  Cb[0] = X[0];
  Cb[1] = X[2];
  f = test_func(X[0],Xb[1][p],X[2]);
  interp = basis_array_interp2d(nd, VarA(nd, ui), dir,p, Cb, basis_pw_linear);
  printf("%d %d: (%g,%g) -> f=%g interp-f=%g\n", dir,p, X[0],X[2], f, interp-f);

  dir = 2;
  p = (n2>1);
  Cb[0] = X[0];
  Cb[1] = X[1];
  f = test_func(X[0],X[1],Xb[2][p]);
  interp = basis_array_interp2d(nd, VarA(nd, ui), dir,p, Cb, basis_pw_linear);
  printf("%d %d: (%g,%g) -> f=%g interp-f=%g\n", dir,p, X[0],X[1], f, interp-f);

  prdivider(0);
  PRF;printf(": 3d interp. at all points with Lagrange:\n");
  Xp[0] = alloc_array(VarA(nd, ui)->n);
  Xp[1] = alloc_array(VarA(nd, ui)->n);
  Xp[2] = alloc_array(VarA(nd, ui)->n);
  forvari(nd,vi, k) Vard(nd,vi)[k] = 666;
  printvar_innode(nd, vi);
  fill_3arrays_with_nodepoints(nd, Xp);
  basis_interp_topoints(nd, VarA(nd, ui), Xp,
                        VarA(nd, vi), Lagrange_of_x);
  printf("u and v should now be the same:\n");
  printvar_innode(nd, vi);
  printvar_innode(nd, ui);

  /***********************************/
  /* test various INTERP_... schemes */
  /***********************************/
  prdivider(0);
  PRF;printf(": 3d interp. with interp_to_pt_typ:\n");
  nd1 = Lnode_myid(mesh, mesh->nmyelm-1); /* my last node??? */
  if(nd1 == nd) nd1 = NULL; //nd1 must differ from nd, NULL signals failure
  if(nd1)
  {
    /* save n, pt_typ of node nd1, and then switch nd1 to P_UNIFORM */
    for(dir=0; dir<3; dir++) n_ori[dir] = nd1->n[dir];
    for(dir=0; dir<3; dir++) p_ori[dir] = nd1->pt_typ[dir];
    printf("set pt_typ to P_UNIFORM on nd1\n");
    //errorexit("It is not allowed to directly call update_node_n_pt_typ. "
    //          "Rather call hp_refine_elms_if_rflag !!!");
    update_node_n_pt_typ(nd1, nd1->n, p_uni);
    forvari(nd,vi, k) Vard(nd,vi)[k] = rand()/RAND_MAX;
    printelm(nd);
    printelm(nd1);
    //printvar_innode(nd, ui);
    //printvar_innode(nd, vi);
    //printvar_innode(nd1, vi);
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("u_nd --INTERP_LAGRANGE-> v_nd1 --INTERP_LAGRANGE-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LAGRANGE,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_LAGRANGE,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("u_nd --INTERP_LAGRANGE-> v_nd1 --INTERP_UNIFORM_TO_n_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LAGRANGE,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_n_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("u_nd --INTERP_LGL_TO_n_UNIFORM-> v_nd1 --INTERP_LAGRANGE-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_LAGRANGE,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    for(dir=0; dir<3; dir++) n_new[dir] = nd1->n[dir]*2;
    printf("now double n on nd1, but keep pt_typ=P_UNIFORM on nd1\n");
    //errorexit("It is not allowed to directly call update_node_n_pt_typ. "
    //          "Rather call hp_refine_elms_if_rflag !!!");
    update_node_n_pt_typ(nd1, n_new, p_uni);
    printelm(nd);
    printelm(nd1);

    ////test speed
    //struct timespec tp1[1];
    //struct timespec tp0[1];
    //getRealTime(tp0);
    //for(i=0; i<1000; i++)
    //  interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    //getRealTime(tp1);
    //printf("time for INTERP_LGL_TO_2n_UNIFORM: %g\n", getTimeDiffIn_s(tp1, tp0));
    //getRealTime(tp0);
    //for(i=0; i<1000; i++)
    //  interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LAGRANGE,1., VarA(nd1,vi));
    //getRealTime(tp1);
    //printf("time for INTERP_LAGRANGE: %g\n", getTimeDiffIn_s(tp1, tp0));
    //exit(88);
    ////==> INTERP_LGL_TO_2n_UNIFORM is 30 times faster than INTERP_LAGRANGE!!!

    printf("u_nd --INTERP_LAGRANGE-> v_nd1 --INTERP_LAGRANGE-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LAGRANGE,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_LAGRANGE,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("u_nd --INTERP_LAGRANGE-> v_nd1 --INTERP_UNIFORM_TO_nO2_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LAGRANGE,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_nO2_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("u_nd --INTERP_LGL_TO_2n_UNIFORM-> v_nd1 --INTERP_LAGRANGE-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_LAGRANGE,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("u_nd --INTERP_LGL_TO_2n_UNIFORM-> v_nd1 --INTERP_UNIFORM_TO_nO2_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_nO2_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    printf("test weights in par basis_BackInterpMatrix:\n");
    strcpy(str, Gets(Par("basis_BackInterpMatrix")));

    Sets(Par("basis_BackInterpMatrix"), "PseudoInv");
    gridpoints_init(mesh);
    printf("basis_BackInterpMatrix = %s\n", Gets(Par("basis_BackInterpMatrix")));
    printf("u_nd --INTERP_LGL_TO_2n_UNIFORM-> v_nd1 --INTERP_UNIFORM_TO_nO2_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_nO2_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    Sets(Par("basis_BackInterpMatrix"), "r_GQ");
    gridpoints_init(mesh);
    printf("basis_BackInterpMatrix = %s\n", Gets(Par("basis_BackInterpMatrix")));
    printf("u_nd --INTERP_LGL_TO_2n_UNIFORM-> v_nd1 --INTERP_UNIFORM_TO_nO2_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_nO2_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    Sets(Par("basis_BackInterpMatrix"), "r_Trapez");
    gridpoints_init(mesh);
    printf("basis_BackInterpMatrix = %s\n", Gets(Par("basis_BackInterpMatrix")));
    printf("u_nd --INTERP_LGL_TO_2n_UNIFORM-> v_nd1 --INTERP_UNIFORM_TO_nO2_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_nO2_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    Sets(Par("basis_BackInterpMatrix"), "r_WT3");
    gridpoints_init(mesh);
    printf("basis_BackInterpMatrix = %s\n", Gets(Par("basis_BackInterpMatrix")));
    printf("u_nd --INTERP_LGL_TO_2n_UNIFORM-> v_nd1 --INTERP_UNIFORM_TO_nO2_LGL-> v_nd:\n");
    interp_to_pt_typ(nd, ui, p_uni, 99,INTERP_LGL_TO_2n_UNIFORM,1., VarA(nd1,vi));
    interp_to_pt_typ(nd1, vi, p_lgl, 99,INTERP_UNIFORM_TO_nO2_LGL,1., VarA(nd,vi));
    diff = Lp_norm_array_diff(VarA(nd,ui),VarA(nd,vi),2);
    printf("diff(u,v)_nd = %g\n\n", diff);

    /* reset basis_BackInterpMatrix */
    Sets(Par("basis_BackInterpMatrix"), str);
    gridpoints_init(mesh);
    printf("reset: basis_BackInterpMatrix = %s\n", Gets(Par("basis_BackInterpMatrix")));
    /* reset n,pt_typ on nd1 */
    printf("reset n, pt_typ on nd1\n");
    //errorexit("It is not allowed to directly call update_node_n_pt_typ. "
    //          "Rather call hp_refine_elms_if_rflag !!!");
    update_node_n_pt_typ(nd1, n_ori, p_ori);
    printelm(nd1);
    printf("\n");
  }

  /* test 2d interp in plane */
  prdivider(0);
  PRF;printf(": 2d interp. in plane with Lagrange:\n");
  Cp[0] = alloc_array1d(100*n2*n2);
  Cp[1] = alloc_array1d(100*n2*n2);
  forvari(nd,vi, k) Vard(nd,vi)[k] = 666;
  //printvar_innode(nd, vi);
  dir = 0;
  p = (n2>1);
  redim_array(Cp[0], 11*p+1,-1,-1);
  fill_2arrays_with_nodepoints(nd, dir, Cp);
  basis_interp2d_topoints(nd, VarA(nd, ui), dir,p,
                          Cp, Xp[0], Lagrange_of_x);
  insert_array_inplane(VarA(nd, vi), dir,p, Xp[0]);
  //printvar_innode(nd, vi);

  dir = 1;
  p = (n2>1);
  redim_array(Cp[0], 14*p+1,-1,-1);
  fill_2arrays_with_nodepoints(nd, dir, Cp);
  basis_interp2d_topoints(nd, VarA(nd, ui), dir,p,
                          Cp, Xp[0], Lagrange_of_x);
  insert_array_inplane(VarA(nd, vi), dir,p, Xp[0]);
  //printvar_innode(nd, vi);

  dir = 2;
  p = (n2>1);
  redim_array(Cp[0], 19*p+1,-1,-1);
  fill_2arrays_with_nodepoints(nd, dir, Cp);
  basis_interp2d_topoints(nd, VarA(nd, ui), dir,p,
                          Cp, Xp[0], Lagrange_of_x);
  insert_array_inplane(VarA(nd, vi), dir,p, Xp[0]);
  printf("u and v should now be the same in plane 1 of all 3 dirs:\n");
  printvar_innode(nd, vi);
  printvar_innode(nd, ui);

  free_array(Cp[0]);
  free_array(Cp[1]);
  free_array(Xp[0]);
  free_array(Xp[1]);
  free_array(Xp[2]);
  free_array(coef);
  return 0;
}



/* print misc_u - test_func */
int print_u_minus_f(tNode *node)
{
  tMesh *mesh = node->pat->mesh;
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");
  tArray *ua = VarA(node, ui);
  tArray *va = VarA(node, vi);
  int dir;
  double *Xb[3];

  prdivider(0);
  PRFs(": v = u - f:\n");

  if(ua!=NULL && va!=NULL)
  {
    int ijk;

    for(dir=0; dir<3; dir++) Xb[dir] = node_Xb(node,dir)->d;

    /* set u to func test_func at grid points */
    forarray(ua, ijk)
    {
      int k = kOfInd_n(ijk, ua->n);
      int j = jOfInd_n_k(ijk, ua->n, k);
      int i = iOfInd_n_jk(ijk, ua->n, j,k);
      double x = Xb[0][i];
      double y = Xb[1][j];
      double z = Xb[2][k];

      va->d[ijk] = ua->d[ijk] - test_func(x,y,z);
    }
  }

  printvar_innode(node, vi);

  return 0;
}

/* test interpolation inside make8children_in_mesh_lns_myln and
   destroy8siblings_in_mesh_lns_myln */
int test_parent_child_interpolation(tMesh *mesh)
{
  tNode *nd;
  int ii;
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");
  int nn[] = { 3,5,5 };
  int no[3];
  //int pt_typ[] = { P_LGL, P_LGL, P_LGL };
  tDat *d0;
  tRef ref[1];

  prdivider(0);
  PRF;printf(": Starting misc. tests.\n");
  enablevar(mesh, ui);
  enablevar(mesh, vi);

  if(Rank0) print_u_minus_f(MyElm0);

  /* get 1st node */
  nd = MyElm0;
  d0 = nd->dat;
  printelm(nd);
  printvar_innode(nd, ui);
  if(d0) printf("1 nd eid=%lu d0:%d %d\n", Node_eid(nd), d0!=NULL, d0->nv);

  /* save nd->n in no */
  for(ii=0; ii<3; ii++) no[ii] = nd->n[ii];

  nd->rflag = 1;
  ref->method = GIVEN_n_P_LGL;
  for(ii=0; ii<3; ii++) ref->n[ii] = nn[ii];
  hrefine_elms_if_rflag(mesh, ref);
  //amr_get_nbelm_elmheaders(mesh);
  //printmesh(mesh);

  //printf("2 nd eid=%lu dat:%d\n", Node_eid(nd), nd->dat!=NULL);
  //if(d0) printf("2b nd eid=%lu d0:%d %d\n", Node_eid(nd), d0!=NULL, d0->nv);
  printf("2c: test_func=%g\n", test_func(-4,-2,-1));
  printf("2c: test_func=%g\n", test_func(-1,-1,-1));
  nd = MyElm0;
  printelm(nd);
  printvar_innode(nd, ui);

  for(ii=0; ii<8; ii++) Elm_MyID(mesh, ii)->rflag = -1;
  ref->method = GIVEN_n_P_LGL;
  for(ii=0; ii<3; ii++) ref->n[ii] = no[ii];
  remove_elms_if_rflag(mesh, ref);
  update_mesh_dt_elm_dt(mesh);
  //amr_get_nbelm_elmheaders(mesh);

  nd = MyElm0;
  printf("3 nd eid=%lu dat:%d\n", Node_eid(nd), nd->dat!=NULL);

  //if(d0) printf("4 nd %p %p %d\n", (void *) nd, (void *) d0, d0->nv);
  printelm(nd);
  printvar_innode(nd, ui);

  print_u_minus_f(nd);

  return 0;
}


/* try some things */
int test_point_finders(tMesh *mesh)
{
  tNode *nd;
  int dir;
  int nn[] = { 3,5,5 };
  double XX0[] = { -4.-1e-12, -1.1, -0.01 };
  double XX1[] = { -4.-0.1,   -1.1, -0.01 };
  double XX2[] = { -2,        -1.1, -0.01 };
  tArray *Xc[3], *Xd[3];
  tEploc eploc[1];
  tElm *elm;

  prdivider(0);
  PRF;printf(": Starting misc. tests.\n");

  /* 1st node (with eid=0) */
  elm = elm_eploc_from_eid(mesh, 0, eploc);
  if(elm) nd = elm;
  else    nd = alloc_elm_of_eploc(mesh, eploc);

  Xc[0] = alloc_array(nn);
  Xc[1] = alloc_array(nn);
  Xc[2] = alloc_array(nn);
  Xd[0] = alloc_array(nn);
  Xd[1] = alloc_array(nn);
  Xd[2] = alloc_array(nn);
  for(dir=0; dir<3; dir++)
  {
    Xc[dir]->d[0] = XX0[dir];
    Xc[dir]->d[1] = XX1[dir];
    Xc[dir]->d[2] = XX2[dir];
  }
  redim_array(Xc[0], 3,1,1);
  redim_array(Xc[1], 3,1,1);
  redim_array(Xc[2], 3,1,1);
  redim_array(Xd[0], 3,1,1);
  redim_array(Xd[1], 3,1,1);
  redim_array(Xd[2], 3,1,1);
  printarray(Xc[0]);
  printarray(Xc[1]);
  printarray(Xc[2]);

  printarray(Xd[0]);
  printarray(Xd[1]);
  printarray(Xd[2]);

  printelm(nd);
  //array_get_XYZ_in_node(nd, Xc, Xd);
  array_find_XYZ_in_node(nd, Xc, Xd[0]);

  //array_XbYbZb_of_XYZ(nd, Xd, Xc);
  printarray(Xc[0]);
  printarray(Xc[1]);
  printarray(Xc[2]);
  printf("in=%d: XX1 %.15e %.15e %.15e\n",
          XYZ_is_in_node(nd, XX1), XX1[0],XX1[1],XX1[2]);
  printarray_int(Xd[0]);
  printarray(Xd[1]);
  printarray(Xd[2]);
  //array_get_XYZ_in_node(nd, Xd, Xc);
  //printarray(Xc[0]);
  //printarray(Xc[1]);
  //printarray(Xc[2]);

  free_array(Xc[0]);
  free_array(Xc[1]);
  free_array(Xc[2]);
  free_array(Xd[0]);
  free_array(Xd[1]);
  free_array(Xd[2]);
  if(!elm) free_elm(nd);

  return 0;
}


/* exchange some surfaces for testing */
int test_ajsurf(tMesh *mesh)
{
  tNode *nd;
  int vi = Ind("misc_v");
  int iX = Ind("X");
  int ix = Ind("x");
  //double *Xbd[3];
  double sum, Sum;
  int test_func_lamAB = Getv(Par("misc_ajsurf_v_init"), "test_func(lam,A,B)");

  prdivider(0);
  PRF;printf(": Hmmm.\n");
  enablevar(mesh, vi);

  /* above we messed with all kinds of things,
     so make sure all coords are set again */
  coordinates_init(mesh);
//nd = Lnode_myid(mesh, 1);
//printvar_innode(nd, ix);

  formylnodes(mesh)
  {
    int ijk;
    //int dir;
    tNode *node = MyLnode;
    tArray *va = VarA(node, vi);

    //for(dir=0; dir<3; dir++) Xbd[dir] = node_Xb(node,dir)->d;

    /* set v to func test_func at grid points */
    forarray(va, ijk)
    {
      //int k = kOfInd_n(ijk, va->n);
      //int j = jOfInd_n_k(ijk, va->n, k);
      //int i = iOfInd_n_jk(ijk, va->n, j,k);
      //double Xb[] = { Xbd[0][i], Xbd[1][j], Xbd[2][k] };
      //double X[3];
      double X[] = { Vard(node, iX)[ijk],
                     Vard(node, iX+1)[ijk], Vard(node, iX+2)[ijk] };
      double x[] = { Vard(node, ix)[ijk],
                     Vard(node, ix+1)[ijk], Vard(node, ix+2)[ijk] };
      tPat *pat = node->pat;
      int p = pat->p;
      double dlam = (p != 0);
      //double dlam = (p > 5);
      double lam = X[0] + dlam;
      //double A = dom!=3 ? X[1] : 2.*(1.-X[1]) + 1.;
      //double A = dom/2 ? X[1] : -X[1];
      double A = X[1];
      double B = X[2];
      //int dom = pat->CI->dom;
      //double B = dom/2 ? X[2] : -X[2];

      //XYZ_of_XbYbZb(node, Xb, X);
      va->d[ijk] = test_func(x[0],x[1],x[2]) + 0.000 * Node_eid(node) * Node_eid(node);
      //va->d[ijk] = test_func(X[0],X[1],X[2]) + 0.000 * Node_eid(node) * Node_eid(node);
      if(test_func_lamAB) va->d[ijk] = test_func(lam,A,B);
      //va->d[ijk] = 1000*Node_eid(node) +100*X[0] +10*X[1] +X[2];
    }
  }

  /* print var */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    printvar_innode(node, vi);
  }

  /* print var in one node again */
  nd = Lnode_myid(mesh, 0); /* my first node */
  printelm(nd);
  printvar_innode(nd, vi);

  /* exchange surfaces */
  prdivider(0);
  PRF;printf(": request_all_vl_surfaces_exchange_mesh\n");
  init_all_vl_surfaces_mesh(mesh, amr->vlSurfExch);
  set_all_vl_mysurf_mesh(mesh, amr->vlSurfExch);
  request_all_vl_surfaces_exchange_mesh(mesh, amr->vlSurfExch);

  /* Here we can do work. MPI is now busy sending buffers */

  /* now get the surfaces and wait for buffers if necessary */
  get_all_vl_surfaces_mesh(mesh, amr->vlSurfExch);

  /* get_all_vl_surfaces_mesh sets ajsurf via interpolation */
  PRF;printf(": get_all_vl_surfaces_mesh has set ajsurf via interpolation\n");

  /* print var in one node yet again with surfaces */
//  nd = Lnode_myid(mesh, 7);
//  printelm(nd);
  //printvar_innode(nd, ix);
  //printvar_innode(nd, Ind("oC0_1"));
  //printvar_innode(nd, Ind("oC1_1"));
//  printvar_innode(nd, vi);

//  nd = Lnode_myid(mesh, 78);
//  printelm(nd);
  //printvar_innode(nd, ix);
  //printvar_innode(nd, Ind("oC0_1"));
  //printvar_innode(nd, Ind("oC1_1"));
//  printvar_innode(nd, vi);

  /* print var in all nodes */
  prdivider(0);
  PRF;printf(": ajsurfdiff on all nodes:\n");
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    printvar_ajsurfdiff(node, vi);
  }

  /* free redundant nbsurf stuff */
  free_all_vl_nbsurf_only_mesh(mesh, amr->vlSurfExch);

  /* print var in all nodes again */
  prdivider(0);
  PRF;printf(": ajsurfdiff on all nodes after freeing nbsurf:\n");
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    printvar_ajsurfdiff(node, vi);
  }

  PRF;printf(": L2 norm of ajsurfdiff:\n");
  sum = 0.;
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    int f;
    double norm_n_f, norm_n_f2;
    char s[100];

    for(f=0; f<6; f++)
    {
      tSurface *sf = node->dat->s[f][vi];
      if(!sf) continue;

      norm_n_f = Lp_norm_array_reldiff(sf->ajsurf, sf->mysurf, 2);
      printf("  nid%ld %s f%d: %g\n", Node_eid(node),
             nodename(node,s,99), f, norm_n_f);
      norm_n_f2 = pow(norm_n_f, 2);
      //#pragma omp atomic
      GEN_Pragma(omp atomic)
      sum += norm_n_f2;
    }
  }
  printf("on this proc: total %.15g\n", sqrt(sum));
  Sum = sum;
  MCK( nMPI_Allreduce(&sum, &Sum, 1, nMPI_DOUBLE, nMPI_SUM) );
  printf("on all procs: total %.15g\n", sqrt(Sum));

  /* after we have printed them, we no longer need the surfaces */
  free_all_vl_surfaces_mesh(mesh, amr->vlSurfExch);
  return 0;
}

/* exchange some indicators for testing */
int test_indc(tMesh *mesh)
{
  tNode *nd;
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");
  tVarList *vl;

  /* varlist with ui and vi */
  vl = vlalloc(mesh);
  vlpush(vl, ui);
  vlpush(vl, vi);

  prdivider(0);
  PRF;printf(": indc.\n");
  enablevar(mesh, vi);

  /* above we messed with all kinds of things,
     so make sure all coords are set again */
  coordinates_init(mesh);

  /* print var */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    printvar_innode(node, vi);
  }

  /* print var in one node again */
  nd = Lnode_myid(mesh, 0); /* my first node */
  printelm(nd);
  printvar_innode(nd, vi);

  /* exchange indc */
  prdivider(0);
  PRF;printf(": request_all_myln_indc_exchange_for_vl\n");
  init_all_myln_myindc_for_vl(mesh, vl, 3);
  /* set indc to something ... */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    long eid = Node_eid(node);
    node->dat->ic[vi]->myindc->d[0] = eid;
    node->dat->ic[vi]->myindc->d[1] = -eid;
  }
  request_all_myln_indc_exchange_for_vl(mesh, vl);

  /* Here we can do work. MPI is now busy sending buffers */

  /* now get the indicators and wait for MPI buffers if necessary */
  get_all_myln_indc_for_vl(mesh, vl);

  /* nbindc should be set now */
  PRF;printf(": get_all_myln_indc_for_vl has set nbindc\n");

  /* print var in all nodes */
  prdivider(0);
  PRF;printf(": print the var indc on all nodes:\n");
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    printvar_indc(node, vi);
  }

  /* after we have printed them, we no longer need the indicators */
  free_all_myln_indc_for_vl(mesh, vl);

  vlfree(vl);
  return 0;
}

/* compute some node avrages */
int test_node_av(tMesh *mesh)
{
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");

  prdivider(0);
  PRF;printf(": node average\n");
  enablevar(mesh, vi);

  /* above we messed with all kinds of things,
     so make sure all coords are set again */
  coordinates_init(mesh);

  /* print var and its average */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;

    prdivider(0);
    printelm(node);
    //printvar_innode(node, vi);
    basis_var_analysis3(node, vi, ui);
    printf("c_{000}*sqrt(2)^3 of vi / 8  = %g\n",
           Vard(node, ui)[0] * pow(sqrt(2.),3.)/8.);
    printf("var_GLquadrature3 of vi / 8  = %g\n",
           var_GLquadrature3(node, vi)/8.);
    printf("var_nodeaverage of vi        = %g\n", var_nodeaverage(node, vi));
  }

  return 0;
}

/* 0d output */
int test_0doutput(tMesh *mesh)
{
  int ui = Ind("misc_u");

  prdivider(0);
  PRF;printf(":\n");
  enablevar(mesh, ui);

  /* above we messed with all kinds of things,
     so make sure all coords are set again */
  coordinates_init(mesh);

  /* print var and its average */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    double *u = Vard(node, ui);
    int ijk;

    forpoints(node, ijk) u[ijk] = 1.0; //node_location(node);
  }

  return 0;
}

/* Jacobian */
int test_Jacobian(tMesh *mesh)
{
  int ui = Ind("misc_u");
  int idXdx = Ind("dXdx");
  int idet_dXbdx = Ind("det_dXbdx"); //coordinates->idet_dXbdx; //Ind("det_dXbdx");

  prdivider(0);
  PRF;printf(": 1/J\n");

  /* above we messed with all kinds of things,
     so make sure all coords are set again */
  coordinates_init(mesh);

  /* print 1/J */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    //double ooJ = Vard_(node, idet_dXbdx); /* contains 1/J */

    printelm(node);
    printvar_innode(node, idet_dXbdx);
  }

  /* compute error in 1/J */
  formylnodes(mesh)
  {
    int ijk;
    //int dir;
    tNode *node = MyLnode;
    double *ud = Vard(node, ui);
    double *det_dXbdx = Vard(node, idet_dXbdx);
    double fac = 8./( (node->bbox[1]-node->bbox[0])*(node->bbox[3]-node->bbox[2])*
                      (node->bbox[5]-node->bbox[4]) );

    /* set v to func test_func at grid points */
    forpoints(node, ijk)
    {
      double dXdx[3][3] =
        {{ Vard(node,idXdx+0)[ijk], Vard(node,idXdx+1)[ijk], Vard(node,idXdx+2)[ijk]},
         { Vard(node,idXdx+3)[ijk], Vard(node,idXdx+4)[ijk], Vard(node,idXdx+5)[ijk]},
         { Vard(node,idXdx+6)[ijk], Vard(node,idXdx+7)[ijk], Vard(node,idXdx+8)[ijk]}};
      ud[ijk] =  dXdx[0][0]*dXdx[1][1]*dXdx[2][2] +
                 dXdx[0][1]*dXdx[1][2]*dXdx[2][0] +
                 dXdx[0][2]*dXdx[1][0]*dXdx[2][1] +
                -dXdx[0][2]*dXdx[1][1]*dXdx[2][0] +
                -dXdx[0][1]*dXdx[1][0]*dXdx[2][2] +
                -dXdx[0][0]*dXdx[1][2]*dXdx[2][0];
      ud[ijk] = fac*ud[ijk] - det_dXbdx[ijk];
    }
  }

  PRF;printf(": error in 1/J\n");

  /* print var ui */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    printvar_innode(node, ui);
  }

  return 0;
}

/* filter */
int test_filter(tMesh *mesh, int Jpow)
{
  //tNode *nd;
  int ui = Ind("misc_u");
  int vi = Ind("misc_v");
  int iX = Ind("X");
  int ix = Ind("x");
  //int iooJ = Ind("det_dXbdx");
  double alp[3], s[3];
  int dn[3];
  int dir;

  prdivider(0);
  PRF;printf(": Jpow=%d\n", Jpow);
  enablevar(mesh, ui);
  enablevar(mesh, vi);

  /* above we messed with all kinds of things,
     so make sure all coords are set again */
  coordinates_init(mesh);

  formylnodes(mesh)
  {
    int ijk;
    //int dir;
    tNode *node = MyLnode;
    double *ud = Vard(node, ui);

    /* set u to func test_func2 at grid points */
    forpoints(node, ijk)
    {
      int lmax[] = { 7,7,7 };// { 3,3,3 };
      //double Xb[] = { Xbd[0][i], Xbd[1][j], Xbd[2][k] };
      double X[] = { Vard(node, iX)[ijk],
                     Vard(node, iX+1)[ijk], Vard(node, iX+2)[ijk] };
      double x[] = { Vard(node, ix)[ijk],
                     Vard(node, ix+1)[ijk], Vard(node, ix+2)[ijk] };
      //tPat *pat = node->pat;
      //int p = pat->p;
      //double dlam = (p != 0);
      //double dlam = (p > 5);
      //double lam = X[0] + dlam;
      //double A = dom!=3 ? X[1] : 2.*(1.-X[1]) + 1.;
      //double A = dom/2 ? X[1] : -X[1];
      //double A = X[1];
      //double B = X[2];
      //int dom = pat->CI->dom;
      //double B = dom/2 ? X[2] : -X[2];

      //XYZ_of_XbYbZb(node, Xb, X);
      ud[ijk] = test_func2(x, lmax, node->n) + 0.000 * Node_eid(node) * Node_eid(node);
      ud[ijk] = test_func2(X, lmax, node->n);
      //ud[ijk] = 1000*Node_eid(node) +100*X[0] +10*X[1] +X[2];
    }
  }
  PRF;printf(": coeffs before filter\n");

  /* print coeffs of ui in vi */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    basis_var_analysis3(node, ui, vi);
    printvar_innode(node, vi);
  }

  /* filter var ui */
  Seti(Par("basis_expfilter_JacobianPower"), Jpow);
  for(dir=0; dir<3; dir++)
  {
    alp[dir] = 36.;
    s[dir] = 32.;
    dn[dir] = 0;
  }
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    expfilter_var(node, ui, alp, s, dn);
  }

  PRF;printf(": coeffs after expfilter_var with Jpow=%d\n", Jpow);

  /* print coeffs of ui in vi again */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    printelm(node);
    basis_var_analysis3(node, ui, vi);
    printvar_innode(node, vi);
  }

  return 0;
}
