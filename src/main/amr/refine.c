/* refine.c */
/* Wolfgang Tichy, 5/2019 */


#include "nmesh.h"
#include "amr.h"

#define PR 0


/* we need amr->sibl1to7_weight */
extern tAMR amr[1];


/* Set n and pt_typ depending on ref->method. pnode is the parent node
   if we do h-refinement, and the current node if we do a p-refinement. */
void hp_refine_set_n_pt_typ(tNode *pnode, tRef *ref, int *n, int *pt_typ)
{
  int d;

  /* default point type for refined node(s) is taken from pnode */
  for(d=0; d<3; d++) pt_typ[d] = pnode->pt_typ[d];

  /* pick n */
  switch(ref->method)
  {
  case PARENT_nO2:
    for(d=0; d<3; d++)
    {
      n[d] = pnode->n[d]/2;
      if(n[d]<1) n[d] = 1;  /* do not allow n[d]<1 */
    }
    break;
  case PARENT_nO2_P1:
    for(d=0; d<3; d++)
    {
      n[d] = pnode->n[d]/2 + 1;
    }
    break;
  case PARENT_nO2_P1IFnG3:
    for(d=0; d<3; d++)
    {
      int pn = pnode->n[d];
      if(pn>3) n[d] = pn/2 + 1; /* add 1, unless pnode->n <= 3 */
      else     n[d] = pn/2;
      if(n[d]<1) n[d] = 1;  /* do not allow n[d]<1 */
    }
    break;
  case PARENT_nO2_P1MOD:
    for(d=0; d<3; d++)
    {
      int pn = pnode->n[d];
      if(pn>3) n[d] = pn/2 + 1;
      else     n[d] = pn - 1;
      if(n[d]<1) n[d] = 1;  /* do not allow n[d]<1 */
    }
    break;
  case GIVEN_n:
    for(d=0; d<3; d++) n[d] = ref->n[d];
    break;

  case PARENT_n_P_LGL:
    for(d=0; d<3; d++)
    {
      n[d] = pnode->n[d];
      pt_typ[d] = P_LGL;
    }
    break;
  case PARENT_n_P_UNIFORM:
    for(d=0; d<3; d++)
    {
      n[d] = pnode->n[d];
      pt_typ[d] = P_UNIFORM;
    }
    break;
  case PARENT_n_P_CHEBEXTR:
    for(d=0; d<3; d++)
    {
      n[d] = pnode->n[d];
      pt_typ[d] = P_CHEBEXTR;
    }
    break;

  case PARENT_nO2_P_LGL:
    for(d=0; d<3; d++)
    {
      if(pnode->n[d]>1) n[d] = pnode->n[d]/2;
      else              n[d] = pnode->n[d];   /* do not allow n=0 */
      pt_typ[d] = P_LGL;
    }
    break;
  case PARENT_nO2_P_UNIFORM:
    for(d=0; d<3; d++)
    {
      if(pnode->n[d]>1) n[d] = pnode->n[d]/2;
      else              n[d] = pnode->n[d];   /* do not allow n=0 */
      pt_typ[d] = P_UNIFORM;
    }
    break;

  case PARENT_2n_P_LGL:
    for(d=0; d<3; d++)
    {
      if(pnode->n[d]>1) n[d] = pnode->n[d]*2;
      else              n[d] = pnode->n[d];   /* keep n=1 */
      pt_typ[d] = P_LGL;
    }
    break;
  case PARENT_2n_P_UNIFORM:
    for(d=0; d<3; d++)
    {
      if(pnode->n[d]>1) n[d] = pnode->n[d]*2;
      else              n[d] = pnode->n[d];   /* keep n=1 */
      pt_typ[d] = P_UNIFORM;
    }
    break;

  case GIVEN_n_P_LGL:
    for(d=0; d<3; d++)
    {
      n[d] = ref->n[d];
      pt_typ[d] = P_LGL;
    }
    break;
  case GIVEN_n_P_UNIFORM:
    for(d=0; d<3; d++)
    {
      n[d] = ref->n[d];
      pt_typ[d] = P_UNIFORM;
    }
    break;
  case GIVEN_n_P_CHEBEXTR:
    for(d=0; d<3; d++)
    {
      n[d] = ref->n[d];
      pt_typ[d] = P_CHEBEXTR;
    }
    break;
  case GIVEN_n_P_LGL_OR_NONUNIFORM:
    for(d=0; d<3; d++)
    {
      n[d] = ref->n[d];
      if(pnode->pt_typ[d] == P_UNIFORM) pt_typ[d] = P_LGL;
      else                              pt_typ[d] = pnode->pt_typ[d];
    }
    break;

  case PARENT_n:
  default:
    for(d=0; d<3; d++) n[d] = pnode->n[d];
  }
}


/* h-refine all nodes on all MPI procs if indicated by node->rflag */
void hrefine_elms_if_rflag(tMesh *mesh, tRef *ref)
{
  ref->type = H_REFINE;
  hp_refine_elms_if_rflag(mesh, ref);
  update_mesh_dt_elm_dt(mesh); //does slow MPI_Allreduce
}

/* p-refine all nodes on all MPI procs if indicated by node->rflag */
void prefine_elms_if_rflag(tMesh *mesh, tRef *ref)
{
  ref->type = P_REFINE;
  hp_refine_elms_if_rflag(mesh, ref);
  update_mesh_dt_elm_dt(mesh); //does slow MPI_Allreduce
}


/* h- or p-refine all elms if indicated by elm->rflag.
   If we h-refine we actually create child elms,
   otherwise we just change the number (and possibly the spacing)
   of points */
void hp_refine_elms_if_rflag(tMesh *mesh, tRef *ref)
{
  struct list_head plist; //list in which we temporarily keep all refined parents
  struct list_head *pos, *sav;

  if(ref->method == REF_METH_DONOTHING) return;

  TIMER_START;

  /* table with missing nb info */
  khash_t(u32_gptr) *ef = kh_init(u32_gptr);

  /* record nb ranks before we make changes */
  khash_t(u32) *nbranks = kh_init(u32);
  amr_khset_add_nb_ranks(mesh, nbranks);

  INIT_LIST_HEAD(&plist);

  /* free surfaces & indc since they will change now anyway */
  evolve_free_communication_structs(mesh);

  /* loop over list with elms */
  list_for_each_safe(pos, sav, &mesh->myelm_head)
  {
    tElm *elm = list_entry(pos, tElm, list);
    int pt_typ[3], n[3];

    //if(elmname_is(elm, "0_700")) { PRFs(":\n  ");printelm_nodeinfo(elm); }

    /* refine only if rflag is set */
    if(elm->rflag > 0)
    {
      /* set n and pt_typ */
      hp_refine_set_n_pt_typ(elm, ref, n, pt_typ);
      //if(elmname_is(elm, "0_700"))
      //  { printref(ref); printf("n[0]=%d pt_typ[0]=%d\n", n[0], pt_typ[0]); }

      if(ref->type == H_REFINE) /* replace elm with its children */
      {
        tElm *child0 = replace_parent_by_8children(elm, n, pt_typ);
        list_add_tail(&elm->list, &plist); //add parent to plist
        set_children_nbinfo_ef(child0, elm, ef);
      }
      else /* p-refine by changing n and pt_typ of elm */
      {
        //if(elmname_is(elm, "0_700")) PRFs(": update_node_n_pt_typ\n");
        update_node_n_pt_typ(elm, n, pt_typ);
      }
    }
  }

  /* now remove/free all old parents */
  list_for_each_safe(pos, sav, &plist)
  {
    tElm *parent = list_entry(pos, tElm, list);
    amr_invalidate_nbinfo_of_all_nbs(parent, 0);
    //int nbs_on_other_rank = amr_invalidate_nbinfo_of_all_nbs(parent, 0);
    //if(nbs_on_other_rank)
    //  amr_remove_mesh_nbelm(Elm_mesh(parent), 0);
    list_del(&parent->list);
    free_elm(parent);
  }

  /* something may have happened to the elms in mesh->nbelm on another rank,
     so we just get rid of mesh->nbelm */
  //prTimeIn_s("before amr_remove_mesh_nbelm_ef ");
  amr_remove_mesh_nbelm_ef(mesh, 0, ef);
  //print_ef(ef);

  /* we need to update the list mesh->myelm with alloc_and_set_mesh_myelm */
  alloc_and_set_mesh_myelm(mesh);

  /* Note: Do we need fnb, if further refine/unref happen right after?
           I.e. does amr_invalidate_nbinfo_of_all_nbs work in this case?
           I think so. So if we care about nothing else the stuff below
           is not needed: */

  /* if a H_REFINE was done we need to update the eids */
  if(ref->type == H_REFINE) update_elm_eids(mesh);
  /* BUT a P_REFINE does not change the eids. So we do nothing! */

  /* alloc_and_set_mesh_myelm, update_elm_eids are needed for both:
       amr_update_elm_nbinfo_if_nnbinfo_negative
       amr_elm_nbinfo_to_elm_fnb                  */

  /* Any refine can change dx and thus dt. So to be safe we could call:
     update_mesh_dt_elm_dt(mesh); //does slow MPI_Allreduce
     BUT that is slow. So we do not call it here!!! */

  /* make sure eids in eplocs of amr_elm_nbinfo are updated as well */
  amr_elm_nbinfo_update_eid_locally_using_fnb_mesh(mesh);

  /* update essential nb info */
  //amr_update_elm_nbinfo_if_nnbinfo_negative(mesh); //remove old nbinfo entries
  amr_update_elm_nbinfo_if_nnbinfo_negative_ef(mesh, nbranks, ef);
  amr_elm_nbinfo_to_elm_fnb(mesh);     //needed for amr_get_nbelm_elmheaders
  amr_elm_nbinfo_set_nnbinfo_mesh(mesh, 1); //make nnbinfo positive

  /* nbelm has elm->n only if we also call amr_get_nbelm_elmheaders */
  amr_get_nbelm_elmheaders(mesh);
  /* now that elms have changed re-init surfaces & indc */
  evolve_init_communication_structs(mesh);

  /* free all in lists of ef */
  amr_khmap_free_all_lists(ef);

  /* free hash tables */
  kh_destroy(u32, nbranks);
  kh_destroy(u32_gptr, ef);

  TIMER_STOP;
}

/* set some nbinfo, record what is missing in ef, and then remove and
   free the old parent */
void set_children_nbinfo_ef(tElm *child0, tElm *parent,
                            khash_t(u32_gptr) *ef)
{
  /* #pragma omp critical (change_mesh_myelm_list) */
  /* NOTE: For some reason gcc's -fsanitize=thread throws a ?false? positive
           if I use a named critical section!
           So replace "GEN_Pragma(omp critical (change_mesh_myelm_list))"
           by "GEN_Pragma(omp critical)" when debugging races!!! */
  //GEN_Pragma(omp critical (change_mesh_myelm_list))
  GEN_Pragma(omp critical)
  {
    /* NOTE: The new children have all zero for nfnb, fnb, and nnbinfo=-1.
             Also, all their neighbors have now the wrong nfnb and nbinfo.
             Even worse, all its neighbors have fnb pointers pointing
             to the parent which will be removed!!!  */
    /* FIXME: Maybe go over parent's nbs and set whatever
              nb-info we can!!! */

    /* we just created the children (child0), now set local nb-info */
    //int amr_set_nbinfo_of_new_children(tElm *child0, tElm *parent)
    // use: connections_get_nbloc_InsidePat

    /* set trivial nb-info among sibs */
    amr_set_intersibling_nbinfo_nnbinfo(child0);

    /* record about which child face we need info from which rank */
    amr_khmap_add_negchildren_forallparentfaces(ef, child0, parent);
    //if(0)//if(elmname_is(parent,"1_5"))
    //{
    //print_ef(ef);
    //abort();
    //}
  }
}

/* find sib with max n and pt_typ among the 8 siblings */
tElm *refine_sib_with_max_np_pt_typ(tElm *sib0)
{
  unsigned char l_sib0 = sib0->eploc->l;
  struct list_head *pos_ijk;
  int ijk;
  int np_LGL     = 0; /* default */
  int np_UNI     = 0; /* default */
  int use_NonUni = 1; /* default: use non-uniform grid (e.g. LGL) */
  tElm *sib_max = NULL;

  /* loop over 8 siblings */
  pos_ijk = &sib0->list;
  for(ijk=0; ijk<8; ijk++)
  {
    tElm *sib = list_entry(pos_ijk, tElm, list);
    tEloc eloc[1];

    /* sanity checks */
    if(!sib->dat)
      errorexit("all 8 siblings need to be on this proc");
    if(sib->eploc->l != l_sib0)
      errorexit("all 8 starting with sib0 must be on same level");
    eloc_from_eploc(eloc, sib->eploc);
    if(eloc->loc[l_sib0-1] != '0' + ijk)
      errorexiti("this is not sib%d", ijk);

    /* look at dir0 to decide if non-uniform or not */
    if((use_NonUni==1) && (sib->pt_typ[0]!=P_UNIFORM))
    {
      if(sib->np > np_LGL) { np_LGL = sib->np;  sib_max = sib; }
    }
    else
    {
      use_NonUni = 0;
      if(sib->np > np_UNI) { np_UNI = sib->np;  sib_max = sib; }
    }

    /* inc pos to next sib */
    pos_ijk = pos_ijk->next;
  }
  if(sib_max==NULL) errorexit("How can sib_max be NULL?");
  return sib_max;
}

/* Unrefine all elms on all MPI procs if indicated by elm->rflag */
void remove_elms_if_rflag(tMesh *mesh, tRef *ref)
{
  struct list_head clist; //temporary list of all removed children
  struct list_head *pos, *sav;
  int num, uref;
  tElm0 *elmar[8];
  khash_t(u32_gptr) *ef = kh_init(u32_gptr); /* table with missing nb info */
  khash_t(u32) *nbranks = kh_init(u32); /* table nb ranks */

  INIT_LIST_HEAD(&clist);

  /* Check if all 8 children were kept together in load bal.,
     if not call load_balance to make it so! */
  if(mesh->sibs_1rank == 0)
  {
    double sibl1to7_weight_sav = Getd(amr->sibl1to7_weight);
    Setd(amr->sibl1to7_weight, 0.);
    load_balance(mesh, 1);
    Setd(amr->sibl1to7_weight, sibl1to7_weight_sav);
  }

  /* We are now going to remove elms. Their parents may be siblings as well,
     but these parent-siblings may not be on the same rank: */
  mesh->sibs_1rank = 0;

  /* free surfaces & indc since they will change now anyway */
  evolve_free_communication_structs(mesh);

  /* record nb ranks before we remove any elms */
  amr_khset_add_nb_ranks(mesh, nbranks);

  /* loop over list with elms */
  num = uref = 0;
  list_for_each(pos, &mesh->myelm_head)
  {
    tElm *sib = list_entry(pos, tElm, list);
    int ijk = elm_get_ijk(sib);

    if(ijk==0) //this is child0
    {
      int pt_typ[3], n[3];
      tElm *parent;
      tElm *sib_max_np;
      struct list_head ch_head;
      int i;

      /* try to get 8 elms, return how many we have on this rank */
      num  = amr_get_8elms_at_elm_start(sib, elmar);

      /* check if the num elms in elmar are indeed siblings and count
         how many want to be refined */
      uref = 0;
      if(amr_elms_are_siblings(num, elmar))
        for(uref=0, i=0; i<num; i++)
          if(elmar[i]->rflag < 0) uref++;

      /* if not all want to be refined, continue with next elm */
      if(uref<num)
      {
        num = 0;  /* do not look beyond these */
        continue;
      }

      /* We need all 8 siblings to be on the rank of sibling0, to refine.
         If num<8 it could be that the other siblings are on the next rank.
         Or it could be that there are no siblings on the next rank, because
         they have been refined. Since our new load balance should collect
         all 8 on one rank we assume that not all 8 siblings exist, and thus
         we do nothing if num<8. */
      if(num<8) continue;

      /* if we get here, replace the 8 siblings by their parent: */
      sib_max_np = refine_sib_with_max_np_pt_typ(sib); //sib with max(np)
      hp_refine_set_n_pt_typ(sib_max_np, ref, n, pt_typ); //set n and pt_typ
      INIT_LIST_HEAD(&ch_head);
      parent = replace_8localchildren_by_parent(sib, n, pt_typ, &ch_head);
      set_parent_nbinfo_ef(parent, &ch_head, ef);
      list_splice_tail(&ch_head, &clist); //add all in ch_head to clist

      /* update pos: set to parent that is now there instead of sib */
      pos = &parent->list;
    }
  }

  /* now remove/free all children */
  list_for_each(pos, &clist)
  {
    tElm *child = list_entry(pos, tElm, list);
    amr_invalidate_nbinfo_of_all_nbs(child, 0);
    //int ret = amr_invalidate_nbinfo_of_all_nbs(child, 0);
    //if(ret) nbs_on_other_rank++;
    /* Note: amr_invalidate_nbinfo_of_all_nbs(child) sets the fnb in
       nbelm that point to child0-7 to NULL, if its 2nd arg is 0 */
  }
  //if(nbs_on_other_rank)
  //  amr_remove_mesh_nbelm(Elm_mesh(parent), 0);
    /* Note: amr_remove_mesh_nbelm cannot invalidate the fnb pointers
       of child0-7, if all pointers to child0-7 in nbelm are NULL
       (See comment above). This means child0-7 then contain invalid
       pointers! But we will free child0-7 very soon. */
  /* free children */
  list_for_each_safe(pos, sav, &clist)
  {
    tElm *child = list_entry(pos, tElm, list);
    list_del(&child->list); //del from clist
    free_elm(child);        //free mem of child child
  }

  /* something may have happened to the elms in mesh->nbelm on another rank,
     so we just get rid of mesh->nbelm */
  //amr_remove_mesh_nbelm(mesh, 0);
  amr_remove_mesh_nbelm_ef(mesh, 0, ef);

  /* we need to update the list mesh->myelm with alloc_and_set_mesh_myelm */
  alloc_and_set_mesh_myelm(mesh);

  /* Note: Do we need fnb, if further refine/unref happen right after?
           I.e. does amr_invalidate_nbinfo_of_all_nbs work in this case?
           I think so. So if we care about nothing else the stuff below
           is not needed: */

  /* some elms have been removed -> we need to update the eids */
  update_elm_eids(mesh);

  /* alloc_and_set_mesh_myelm, update_elm_eids are needed for both:
       amr_update_elm_nbinfo_if_nnbinfo_negative
       amr_elm_nbinfo_to_elm_fnb                  */

  /* Any refine can change dx and thus dt. So to be safe we could call:
     update_mesh_dt_elm_dt(mesh); //does slow MPI_Allreduce
     BUT that is slow. So we do not call it here!!! */

  /* make sure eids in eplocs of amr_elm_nbinfo are updated as well */
  amr_elm_nbinfo_update_eid_locally_using_fnb_mesh(mesh);

  /* update essential nb info */
  //amr_update_elm_nbinfo_if_nnbinfo_negative(mesh); //remove old nbinfo entries
  amr_update_elm_nbinfo_if_nnbinfo_negative_ef(mesh, nbranks, ef);
  amr_elm_nbinfo_to_elm_fnb(mesh);     //needed for amr_get_nbelm_elmheaders
  amr_elm_nbinfo_set_nnbinfo_mesh(mesh, 1); //make nnbinfo positive

  /* nbelm has elm->n only if we also call amr_get_nbelm_elmheaders */
  amr_get_nbelm_elmheaders(mesh);
  /* now that elms have changed re-init surfaces & indc */
  evolve_init_communication_structs(mesh);

  /* free all in lists of ef */
  amr_khmap_free_all_lists(ef);

  /* free hash tables */
  kh_destroy(u32, nbranks);
  kh_destroy(u32_gptr, ef);
}

/* set some nbinfo and then free the children in ch_head */
void set_parent_nbinfo_ef(tElm *parent, struct list_head *ch_head,
                          khash_t(u32_gptr) *ef)
{
  /* #pragma omp critical (change_mesh_myelm_list) */
  /* NOTE: For some reason gcc's -fsanitize=thread throws a ?false? positive
           if I use a named critical section!
           So replace "GEN_Pragma(omp critical (change_mesh_myelm_list))"
           by "GEN_Pragma(omp critical)" when debugging races!!! */
  //GEN_Pragma(omp critical (change_mesh_myelm_list))
  GEN_Pragma(omp critical)
  {
    /* NOTE: This new parent has all zero for nfnb, fnb, and nnbinfo=-1.
             Also, all its neighbors have now the wrong nfnb and nbinfo.
             Even worse, all its neighbors have fnb pointers pointing
             to the children which will be removed!!!  */
    /* FIXME: Maybe go over children's nbs and set whatever
              nb-info we can!!! */
    /* we just created the parent, now set local nb-info */
    //int amr_set_nbinfo_of_new_parent(tElm *parent, struct list_head *ch_head)
    // use: connections_get_nbloc_InsidePat

    /* record about which parent face we need info from which rank */
    amr_khmap_add_negparent_forallchildrenfaces(ef, parent, ch_head);
  }
}


/* Unrefine all elms on all MPI procs if indicated by elm->rflag .
   This version should also work when the 8 siblings to be removed are
   on different MPI ranks, BUT it is unfinshed! */
void remove_elms_if_rflag__general(tMesh *mesh, tRef *ref)
{
  int rank = nMPI_rank();
  ulong myeidlim = mesh->eidlim[rank];
  //struct list_head *pos;

  /* arrays with missing eids and elmheaders */
  ulong neids;
  ulong eidarr[8];
  tElm0 elm0[8];
  int num, uref;
  tElm0 *elmar[8];
  int i;

  num = uref = 0;
  formyelms_noomp(mesh)
  {
    tElm *elm  = MyElm;
    ulong myid = MyID;
    //ulong eid  = Elm_eid(elm);
    int ijk = elm_get_ijk(elm);

    if(ijk==0)
    {
      /* try to get 8 elms, return how many we have on this rank */
      num  = amr_get_8elms_at_myid(mesh, myid, elmar);

      /* check if the num elms in elmar are indeed siblings and count
         how many want to be refined */
      uref = 0;
      if(amr_elms_are_siblings(num, elmar))
        for(uref=0, i=0; i<num; i++)
          if(elmar[i]->rflag < 0) uref++;

      //FIXME: do we want this:
      ///* if not all want to be refined, erase their rflags */
      //if(uref<num)
      //  for(uref=0, i=0; i<num; i++)
      //    elmar[i]->rflag = 0;

      /* if not all want to be refined, continue with next elm */
      if(uref<num)
      {
        num = 0;  /* do not look beyond these */
        continue;
      }
    }
  }

  /* ask for all the eids that we need beyond my rank */
  neids = 8 - num;

  /* set the eids I need beyond what I have */
  for(i=0; i<neids; i++) eidarr[i] = myeidlim+i;

  /* get elmheader for all in eidarr */
  amr_get_elm0_for_eids(mesh, neids, eidarr, elm0);

  /* add elm0 from other ranks to elmar */
  for(i=0; i<neids; i++)
    elmar[num+i] = &(elm0[i]);

  uref = 0;
  if(amr_elms_are_siblings(8, elmar))
    for(i=0; i<8; i++)
      if(elmar[i]->rflag < 0) uref++;

  /* get the neids missing elms onto my rank */

  /* change myelm_head only if all 8 want to be refined */
  if(uref==8)
  {
    /* insert elm0 after current end of list */
    for(i=0; i<neids; i++)
    {
      tElm *elm = alloc_elm_init_pat(mesh, elm0[i].eploc->p); /* fresh elm */
      memcpy(elm, &(elm0[i]), sizeof(tElm0)); /* init elm from r_elms[i] */
      /* now add elm to the end of list in mesh */
      list_add_tail(&elm->list, &mesh->myelm_head);
    }
  }

  /////////////////////////////////////////////////////////////////////////
  printf("PROBLEM !!!\n"
         "How do I tell the other ranks to mark the elms that I want?\n"
         "NOTE: load_exchange_dat_after_moving_elms only works if they set"
         "their dat->info->desrank equal to my rank!!!");
  errorexit("I give up because this PROBLEM has no easy solution!");
  /////////////////////////////////////////////////////////////////////////

  /* free surfaces & indc since they will change now anyway */
  evolve_free_communication_structs(mesh);

  /* move dat to correct ranks now */
  load_exchange_dat_after_moving_elms(mesh);

  //alloc_and_set_mesh_myelm(mesh);
  //NOTE: update_mesh_myln_node_nid call causes an update of mesh->myelm

  //FIXME: adapt  update_mesh_myln_node_nid
  update_mesh_myln_node_nid(mesh);

  //FIXME: call function that set's up elm->fnb and such...
  //       maybe also update_mesh_myln_node_nid ???

  /* now that nodes are elsewhere re-init surfaces & indc */
  evolve_init_communication_structs(mesh);


  ////////////////////////////////////////////////////////////////////


  /* FIXME: This does not update the list mesh->myelm!
            Only the linked list mesh->myelm_head is changed here */

  errorexit("finish: void remove_elms_if_rflag(tMesh *mesh, tRef *ref)");
  //0th  get all 8 sibling children onto one MPI rank
  //     (we have most of this above)

  /* if not all 8 want to be refined we do nothing */
  if(uref<8) return;

  //1st Call:
  //tElm *replace_8localchildren_by_parent(tElm *child0, int n[3], int pt_typ[3],
  //                                       struct list_head *ch_head)

  //2nd Call:
  //void set_parent_nbinfo_ef(tElm *parent, struct list_head *ch_head)
}




/***************************************************************************/
/* helper functions */
/***************************************************************************/

/* helper func to reset rflag in all nodes */
void refine_set_rflag_forall_nodes(tMesh *mesh, int rflag)
{
  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    node->rflag = rflag;
  }
}

/* helper func to set use_fv flag in all nodes that have rflag set */
void refine_set_use_fv_if_rflag(tMesh *mesh, int use_fv)
{
  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    if(node->rflag) node->dat->info->use_fv = use_fv;
  }
}

/* helper func to set use_fv flag in all nodes that have pt_typ */
void refine_set_use_fv_if_pt_typ(tMesh *mesh, int pt_typ[3], int use_fv)
{
  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    int d, equal;

    equal=1;
    for(d=0; d<3; d++)
      if(node->pt_typ[d] != pt_typ[d]) { equal=0; break; }
    if(equal) node->dat->info->use_fv = use_fv;
  }
}

/* helper func to set use_fv flag in all elms that have
   pt_typ[d]=Ptyp for all d */
void refine_set_use_fv_if_Ptyp(tMesh *mesh, int Ptyp, int use_fv)
{
  int pt_typ[] = { Ptyp,Ptyp,Ptyp };
  refine_set_use_fv_if_pt_typ(mesh, pt_typ, use_fv);
}

/* set use_fv flag to 1 in all nodes that have pt_typ=P_UNIFORM
   and set use_fv flag to 0 in all other nodes */
void refine_set_use_fv_true_iff_P_UNIFORM(tMesh *mesh)
{
  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    int d, usefv;

    usefv=0;
    for(d=0; d<3; d++)
      if(node->pt_typ[d] == P_UNIFORM) { usefv=1; break; }

    node->dat->info->use_fv = usefv;
  }
}

/* Synchronize ref->method on all procs. This assumes that some procs have
   ref->method=REF_METH_DONOTHING, while others have one particular
   value that is higher. We use MPI_Allreduce to set them all to the max
   ref->method. */
int refine_synchronize_ref_method(tRef *ref)
{
  int Max_method = ref->method;

  MCK( nMPI_Allreduce(&(ref->method), &Max_method, 1, nMPI_INT, nMPI_MAX) );
  ref->method = Max_method;
  return Max_method;
}

/* set dat->info->unlimited flag for all elms */
void refine_set_datinfo_unlimited_mesh(tMesh *mesh, int unlimited)
{
  formyelms(mesh)
  {
    tElm *elm = MyElm;
    tDat *dat = elm->dat;
    if(dat) dat->info->unlimited = unlimited;
  }
}


/***************************************************************************/
/* functions we can call to h-refine in some particular way */
/***************************************************************************/

/* h-refine all nodes that have neighbors whose level is greater by an
   amount dl than that of each node. This makes only sense if dl>=1 */
void hrefine_nodes_if_nb_finer_by_dl(tMesh *mesh, int dl, tRef *ref)
{
  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    int f, ni;

    /* mark nodes as to be refined if nb is more refined */
    for(f=0; f<6; f++)
      for(ni=0; ni<node->nfnb[f]; ni++)
      {
        tNode *nb = node->fnb[f][ni];
        if(Elm_l(nb) - Elm_l(node) >= dl) node->rflag = ref->method;
      }
  }
  hrefine_elms_if_rflag(mesh, ref);
}

/* h-refine all nodes that have finer neighbors */
void hrefine_nodes_if_nb_finer(tMesh *mesh, tRef *ref)
{
  hrefine_nodes_if_nb_finer_by_dl(mesh, 1, ref);
}


/* h-refine all nodes up to level l */
void hrefine_mesh_to_level(tMesh *mesh, int l)
{
  int i, ref, Ref;
  tRef rf[1];
  rf->method = PARENT_n;

  for(i=0; i<l; i++)
  {
    ref = 0;
    formyelms_noomp(mesh)
    {
      tElm *elm = MyElm;
      if(Elm_l(elm) < l)
      {
        elm->rflag = rf->method; /* flag elm for refinement */
        ref++;                   /* count number of elms that need refinement */
      }
      else
      {
        elm->rflag = 0;
      }
    }
    /* check if anyone has set the rflag, if yes call hrefine_elms_if_rflag */
    Ref = ref;
    MCK( nMPI_Allreduce(&ref, &Ref, 1, nMPI_INT, nMPI_LOR) );
    if(Ref)
    {
      hrefine_elms_if_rflag(mesh, rf);
      if(PR)
      {
        PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
        printmesh(mesh);
      }
    }
    else
    {
      break;
    }
  }
}

/* like hrefine_mesh_to_level, but load balance after each level is created */
void hrefine_mesh_to_level_loadbalance(tMesh *mesh, int l)
{
  int i;
  for(i=0; i<=l; i++)
  {
    hrefine_mesh_to_level(mesh, i);
    simple_load_balance(mesh);
  }
}

/* coarsen all nodes up to level l */
void hcoarsen_mesh_to_level(tMesh *mesh, int l)
{
  int ref, Ref;
  tRef rf[1];
  rf->method = PARENT_n;

  do
  {
    ref = 0;
    formyelms_noomp(mesh)
    {
      tElm *node = MyElm;
      if(Elm_l(node) > l)
      {
        node->rflag = -rf->method; /* flag node for unrefinement */
        ref++;                     /* count number of nodes that need refinement */
      }
      else
      {
        node->rflag = 0;
      }
    }
    /* check if anyone has set the rflag, if yes call remove_elms_if_rflag */
    Ref = ref;
    MCK( nMPI_Allreduce(&ref, &Ref, 1, nMPI_INT, nMPI_LOR) );
    if(ref)
    {
      remove_elms_if_rflag(mesh, rf);
      if(PR)
      {
        PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
        printmesh(mesh);
      }
    }
  } while(ref);
  update_mesh_dt_elm_dt(mesh);
}

/* h-refine patch number p in mesh */
void hrefine_pat(tMesh *mesh, int p)
{
  tPat *pat = mesh->pat[p];
  tRef rf[1];
  rf->method = PARENT_n;

  formyelms(mesh)
  {
    tElm *elm = MyElm;
    if(elm->pat == pat) elm->rflag = rf->method;
    else                elm->rflag = 0;
  }
  hrefine_elms_if_rflag(mesh, rf);
  if(PR)
  {
    PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
    printmesh(mesh);
  }
}

/* unrefine patch number p in mesh */
void hcoarsen_pat(tMesh *mesh, int p)
{
  tPat *pat = mesh->pat[p];
  tRef rf[1];
  rf->method = PARENT_n;

  formyelms(mesh)
  {
    tElm *elm = MyElm;
    if(elm->pat == pat) elm->rflag = -rf->method;
    else                elm->rflag = 0;
  }
  remove_elms_if_rflag(mesh, rf);
  update_mesh_dt_elm_dt(mesh);
  if(PR)
  {
    PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
    printmesh(mesh);
  }
}


/* refine to better resolve nodes where limiting occured */
void hrefine_pcoarsen_nodes_if_nlim(tMesh *mesh)
{
  tRef ref[1];
  ref->method = PARENT_nO2_P1;

  /* look for nodes where limiting occured and refine them */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    /* flag refinement if we have more than 1 point */
    if(node->dat->info->nlim && node->np > 1)
      node->rflag = ref->method;
    else
      node->rflag = 0;

    //if(node->rflag)
    //{
    //  char s[100];
    //  printf("%s: nlim=%d rflag=%d\n", nodename(node,s,99),
    //         node->dat->info->nlim, node->rflag);
    //}
  }
  hrefine_elms_if_rflag(mesh, ref);

  if(PR)
  {
    PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
    printmesh(mesh);
  }
  //exit(9);
}


/* remove previously refined nodes if no limiting occured */
void undo_hrefine_pcoarsen_nodes_if_zero_nlim(tMesh *mesh)
{
  tRef ref[1];
  ref->method = PARENT_nO2_P1;

  /* look for nodes where no limiting occured */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    //tNode *parent = node->parent;
    errorexit("tNode *parent = node->parent;  no longer works");
    tNode *parent = NULL; //FIXME: this is wrong!!!
    int p_np, p_rflag;

    if(parent)
    {
      p_np = parent->np;
      p_rflag = parent->rflag;
    }
    else
    {
      p_np = p_rflag = 0;
    }

    /* flag h-unrefinement if parent has more points */
    if( (node->dat->info->nlim==0) && (node->np < p_np) && (p_rflag == ref->method) )
      node->rflag = -ref->method;
    else
      node->rflag = 0;

    //if(node->rflag)
    //{
    //  char s[100];
    //  printf("%s: nlim=%d rflag=%d\n", nodename(node,s,99),
    //         node->dat->info->nlim, node->rflag);
    //}
  }
  remove_elms_if_rflag(mesh, ref);
  update_mesh_dt_elm_dt(mesh);

  if(PR)
  {
    PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
    printmesh(mesh);
  }
}

/* use limiter data in node->dat->info->nlim to decide if and where we refine */
int resolve_shocks_using_nlim(tMesh *mesh)
{
  undo_hrefine_pcoarsen_nodes_if_zero_nlim(mesh);
  hrefine_pcoarsen_nodes_if_nlim(mesh);
  return 0;
}


/************************************************************************/
/* h-refine in nested spherical regions */
/************************************************************************/

/* refine within a sphere centered on (xc[0],xc[1],xc[2]) */
int hrefine_once_within_sphere(tMesh *mesh, double radius, double xc[3],
                               tRef *ref)
{
  int cnt = 0;

  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    double nc[3], r;

    /* find position of node center nc */
    set_nodecenter_xyz(node, nc);

    /* distance from xc to nc */
    r = Cart_distance_x0_x1(node, nc, xc);

    //pr3v("xc",xc);
    //pr3v("nc",nc);
    //printf(" radius=%g r=%g\n", radius, r);

    if(r<=radius)
    {
      node->rflag = ref->method;
      cnt++;
    }
  }
  hrefine_elms_if_rflag(mesh, ref);
  return cnt;
}

/************************************************************************/
/* h-refine concentric nested spherical regions
         _______
      __/       \__
     /    _____    \    radius : radius of innermost sphere
    /    /     \    \   xc     : center of spheres
   /    /   _   \    \  levels : number of refinement levels we add
  |    |   |_|   |    |
   \    \       /    /  this should be controled by pars like:
    \    \_____/    /   amr_hrefine_sphere_radius : radius of innermost sphere
     \__         __/    amr_hrefine_sphere_levels : how many spheres we add
        \_______/
 */
void hrefine_sphere(tMesh *mesh, double radius, double xc[3], int levels)
{
  tRef ref[1];
  ref->type   = H_REFINE;
  ref->method = PARENT_n;
  int i;
  double r;

  r = radius * pow(2., levels-1);
  for(i=0; i<levels; i++)
  {
    int cnt = hrefine_once_within_sphere(mesh, r, xc, ref);
    PRF;printf(": refined %d nodes within r=%g\n", cnt, r);
    r = r*0.5;
  }
}

/* use hrefine_sphere together with simple_load_balance */
void hrefine_sphere_loadbalance(tMesh *mesh, double radius, double xc[3],
                                int levels)
{
  int i;
  double r;

  r = radius * pow(2., levels-1);
  for(i=0; i<levels; i++)
  {
    hrefine_sphere(mesh, r, xc, 1);
    simple_load_balance(mesh);
    r = r*0.5;
  }
}


/************************************************************************/
/* h-refine or coarsen up to a specific level */
/************************************************************************/

/* h-refine or coarsen once to get closer to desired level of refinement
   as returned by the function desired_l */
int hadapt_towards_desired_l(tMesh *mesh,
                             int (*desired_l)(tElm *elm, void *p), void *par,
                             tRef *ref)
{
  int min_dl = INT_MAX;
  int Min_dl;

  /* go over mesh to set elm->rflag */
  formyelms2(mesh, reduction(min:min_dl))
  {
    tElm *elm = MyElm;
    int l = Elm_l(elm);
    int l_des = desired_l(elm, par);
    int dl = l - l_des;

    if(dl<0)       elm->rflag = +ref->method;  /* flag refine */
    else if(dl==0) elm->rflag = 0;
    else if(dl>0)  elm->rflag = -ref->method;  /* flag de-refine */

    if(dl<min_dl) min_dl = dl; /* save smallest dl */

    //printeploc(elm->eploc);
    //printf(": dl=%d min_dl=%d\n", dl, min_dl);
  }

  //FIXME: Consider if we should call: loadtimer_reset_mesh(mesh) !!!
  // After all remove_elms_if_rflag might call load_balance(mesh, 1)
  // and if the timers are  incorrect because of prev ref./deref. the
  // balance is all wrong...

  /* de-refine first where needed */
  remove_elms_if_rflag(mesh, ref);

  /* now refine where needed */
  hrefine_elms_if_rflag(mesh, ref);

  /* use MPI to get Min_dl */
  Min_dl = min_dl;
  MCK( nMPI_Allreduce(&min_dl, &Min_dl, 1, nMPI_INT, nMPI_MIN) );

  return Min_dl;
}

/* call hadapt_towards_desired_l until every elm has ref level l we want */
int hadapt_to_desired_l(tMesh *mesh, int lmax,
                        int (*desired_l)(tElm *elm, void *p), void *par)
{
  int l;
  tRef ref[1];
  ref->type   = H_REFINE;
  ref->method = PARENT_n;

  /* adapt only lmax times to avoid situations where desired_l malfunctions.
     E.g. center_amr_l can alternate between refine & de-refine for certain
     regions as it only checks grid points. */
  for(l=0; l<lmax; l++)
    if(hadapt_towards_desired_l(mesh, desired_l, par, ref) >= 0) break;

  /* the refines/derefines likely caused an imbalance, so balance load */
  PRFs(": final ");
  load_balance(mesh, 1);

  /* update dt once */
  update_mesh_dt_elm_dt(mesh);

  /* zero all rflags */
  refine_set_rflag_forall_nodes(mesh, 0);

  /* make sure use_fv flags are set */
  refine_set_use_fv_true_iff_P_UNIFORM(mesh);

  /* call evo limiters in all newly created elms (opt=2) */
  evolve_limiter_mesh(mesh, mesh->evosys->u, 2);
  refine_set_datinfo_unlimited_mesh(mesh, 0); //mark elms as now limited

  return 0;
}


/************************************************************************/
/* p-refine under certain conditions */
/************************************************************************/

/* p-refine all nodes that have neighbors that have uniform grid spacing
   in any direction */
void prefine_nodes_if_nb_uniform_in_any_dir(tMesh *mesh, tRef *ref)
{
  /* go over mesh */
  formylnodes(mesh)
  {
    tNode *node = MyLnode;
    int f, ni;

    /* mark nodes as to be refined if nb has uniform grid spacing */
    for(f=0; f<6; f++)
      for(ni=0; ni<node->nfnb[f]; ni++)
      {
        tNode *nb = node->fnb[f][ni];

        if(nb->pt_typ[0]==P_UNIFORM ||
           nb->pt_typ[1]==P_UNIFORM ||
           nb->pt_typ[2]==P_UNIFORM)
          node->rflag = ref->method;
        /* FIXME: skip nodes that already have the same refinement as asked
                  for in ref */
      }
  }
  prefine_elms_if_rflag(mesh, ref);
}

/* p-refine patch number p in mesh to have n[] points */
void prefine_pat(tMesh *mesh, int p, int n[3])
{
  tPat *pat = mesh->pat[p];
  tRef rf[1];
  rf->method = GIVEN_n;
  rf->n[0] = n[0];
  rf->n[1] = n[1];
  rf->n[2] = n[2];

  formyelms(mesh)
  {
    tElm *elm = MyElm;
    if(elm->pat == pat) elm->rflag = rf->method;
    else                elm->rflag = 0;
  }
  prefine_elms_if_rflag(mesh, rf);
  if(PR)
  {
    PRF;printf(": On rank%d mesh is now:\n", nMPI_rank());
    printmesh(mesh);
  }
}

/* p-refine on outer boundary if we do not use P_UNIFORM there.
   E.g. if we use ref->method=PARENT_n_P_CHEBEXTR we can switch to
   P_CHEBEXTR on outer boundary. */
void prefine_on_OUTERBOUND_ifnot_P_UNIFORM(tMesh *mesh, tRef *ref)
{
  /* go over mesh */
  formyelms(mesh)
  {
    tElm *elm = MyElm;
    int face;
    int n[3];
    int pt_typ[3];

    /* set local int arrays n, pt_typ from ref->method */
    hp_refine_set_n_pt_typ(elm, ref, n, pt_typ);

    for(face=0; face<6; face++)
    {
      if(Elm_on_OUTERBOUND(elm, face))
      {
        int UNI, same_pt_typ, d;

        UNI = same_pt_typ = 0;
        for(d=0; d<3; d++)
        {
          /* check if elm is P_UNIFORM */
          if(elm->pt_typ[d] == P_UNIFORM) UNI++;
          /* count dirs in which elm is already the same pt_typ we specify */
          if(elm->pt_typ[d] == pt_typ[d]) same_pt_typ++;
        }

        /* if we have e.g. P_LGL and pt_typ=P_CHEBEXTR switch to P_CHEBEXTR */
        if(UNI || (same_pt_typ==3))
          elm->rflag = 0;
        else
          elm->rflag = ref->method;
      }
    }
  }

  /* now p-refine where needed */
  prefine_elms_if_rflag(mesh, ref);

  /* zero all rflags */
  refine_set_rflag_forall_nodes(mesh, 0);
}
