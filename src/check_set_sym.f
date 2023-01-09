      module check_set_sym


      implicit none
      contains

c checks pairwise AB Lennard Jones vdW interaction energies of every
c pair of atoms in pre- and post-symmetry op sets.
c returns .true. immediately if any pair is above the threshold energy.
c returns .false. if all pass.
      function set_fails_symmetry_op(symm_mate_lj, set, db2lig,
     &    sym_thresh, max_lig_lig_vdw, maxtyv, sra, srb, curmatch,
     &    match, maxor)
     &    result(fails_check)

      use db2type
      use matchtype
      use transfm_conf

      integer, intent(in) :: set
      type(db2), intent(inout) :: db2lig !ligand information
      real, intent(in) :: sym_thresh !threshold provided by user in INDOCK
      integer, intent(in) :: maxtyv !how many vdw atom types there are
      real, intent(in) :: sra(maxtyv), srb(maxtyv) !square roots of vdw types
      integer, intent(in) :: curmatch !which match of trans/rots to do
      type(matcht), intent(in) :: match
      integer, intent(in) :: maxor !the size of many arrays that store information about orientations

      ! XXX: Doesn't play nice with GFortran (TS)
      !logical, intent(out) :: fails_check
      logical :: fails_check

      real, dimension(3, 3) :: rot_mat !symmetry op rotation matrix
      real, dimension(3) :: transl_vec !symmetry op translation vector

      real dist_thresh !distance below which constraint fails; needed for constraint #1 or #3
      !real energy_thresh !energy above which constraint fails; needed for constraint #2 only

      real max_lig_lig_vdw !lig-lig vdw above which constraint fails

      real dist_0 !distance that minimizes LJ potential

      integer tempconfnum_i, tempconfnum_j
      integer tempconf_i, tempconf_j
      integer tempcoord_i, tempcoord_j, tempatom_i, tempatom_j
      integer c ! 1,2,3 (x,y,z)
      real xyz_i(3), xyz_j_pre_sym(3), xyz_j_post_sym(3) !location for each atom, pre- & post-sym
      real vdw_sqrt_a !vdW square root A for each atom pair
      real vdw_sqrt_b !vdW square root B for each atom pair
      real vdw_sqrt_a_ii, vdw_sqrt_b_ii
      real vdw_sqrt_a_jj, vdw_sqrt_b_jj
      real vdw_sqrt_a_ij, vdw_sqrt_b_ij

      real dist_sq_ij
      real lj_pot  !lennard-jones potential

      real, intent(inout) ::  symm_mate_lj  !running total LJ potential for a symmetry mate pair

      rot_mat = transpose(reshape((/ 
     &  1., 0.019, 0.,
     &  -0.019, 1., 0.,
     &  0., 0., 1.
     &  /), shape(rot_mat)))
      transl_vec = (/ -2.238, 2.266, 4.747 /)

      symm_mate_lj = 0.0

      ! this is apparently necessary in order to get symmetry filter to work ???
c      do tempconfnum_j = 1, db2lig%set_conf_len(set)
c        tempconf_j = db2lig%set_conf(set, tempconfnum_j)
c        call run_transfm_conf(tempconf_j, curmatch, db2lig,
c     &      match, maxor)     !match-picked transformation
c      enddo

      !the way to get dist_thresh in case of constraint #1 only (see below for #3)
      dist_thresh = sym_thresh**2  ! use square of specified distance cutoff to improve efficiency

      !the way to get energy_thresh in case of constraint #2 only
      !energy_thresh = sym_thresh

      !
      do tempconfnum_j = 1, db2lig%set_conf_len(set)
        tempconf_j = db2lig%set_conf(set, tempconfnum_j)

        do tempcoord_j = db2lig%conf_coord(1, tempconf_j),
     &      db2lig%conf_coord(2, tempconf_j)

          tempatom_j = db2lig%coord_index(2, tempcoord_j)
          do c = 1, 3
            xyz_j_pre_sym(c) = db2lig%transfm_coords(c,
     &          tempatom_j)
          enddo

          !apply symmetry operation to atom
          do c = 1, 3
            xyz_j_post_sym(c) = dot_product(xyz_j_pre_sym,
     &          rot_mat(c, :)) + transl_vec(c)
          enddo

c          write(6,*) "tempconf_j=", tempconf_j
c          write(6,*) "tempatom_j=", tempatom_j
c          write(6,*) "xyz_j_pre_sym=", xyz_j_pre_sym
c          write(6,*) "xyz_j_post_sym=", xyz_j_post_sym
c          write(6,*) "atom_vdwtype=", db2lig%atom_vdwtype(tempatom_j)

          do tempconfnum_i = 1, db2lig%set_conf_len(set)
            tempconf_i = db2lig%set_conf(set, tempconfnum_i)

            do tempcoord_i = db2lig%conf_coord(1, tempconf_i),
     &          db2lig%conf_coord(2, tempconf_i)

              tempatom_i = db2lig%coord_index(2, tempcoord_i)
              do c = 1, 3
                xyz_i(c) = db2lig%transfm_coords(c, tempatom_i)
              enddo

              vdw_sqrt_a_ii = sra(db2lig%atom_vdwtype(tempatom_i))
              vdw_sqrt_b_ii = srb(db2lig%atom_vdwtype(tempatom_i))

              vdw_sqrt_a_jj = sra(db2lig%atom_vdwtype(tempatom_j))
              vdw_sqrt_b_jj = srb(db2lig%atom_vdwtype(tempatom_j))

              vdw_sqrt_a_ij = vdw_sqrt_a_ii * vdw_sqrt_a_jj
              vdw_sqrt_b_ij = vdw_sqrt_b_ii * vdw_sqrt_b_jj

              !get squared euclidean distance between pre- and post-sym atoms
              dist_sq_ij = 0.
              do c = 1, 3
                dist_sq_ij = dist_sq_ij +
     &              ((xyz_i(c)-xyz_j_post_sym(c))**2)
              enddo

              !the way to get lj_pot in case of constraint #2 only
              !lj_pot = (vdw_sqrt_a_ij/(dist_sq_ij**12))-
     &        !    (vdw_sqrt_b_ij/(dist_sq_ij**6))

              !the way to get dist_thresh in case of constraint #3 only (see above for #1)
              !dist_0 = (2.*vdw_sqrt_a_ij/vdw_sqrt_b_ij)**(1./6.)
              !dist_thresh = dist_0/((1.+sqrt(1.-sym_thresh))**(1./6.))
              !dist_thresh = dist_thresh**2  !get squared distance

              !sym check
              if (dist_sq_ij .lt. dist_thresh) then  !use for constraint #1 or #3
              !if (lj_pot .gt. energy_thresh) then  !use for constraint #2 only
                fails_check = .true. !short circuit out of loop
c                write(6,*) "set=", set
c                write(6,*) "tempconf_i=", tempconf_i
c                write(6,*) "tempconf_j=", tempconf_j
c                write(6,*) "sym_thresh=", sym_thresh
c                write(6,*) "dist_0=", dist_0
c                write(6,*) "dist_thresh=", dist_thresh
c                write(6,*) "dist_sq_ij=", dist_sq_ij
c                write(6,*) "xyz_i=", xyz_i
c                write(6,*) "xyz_j_pre_sym=", xyz_j_pre_sym
c                write(6,*) "xyz_j_post_sym=", xyz_j_post_sym
c                write(6,*) "vdw_sqrt_a_ij=", vdw_sqrt_a_ij
c                write(6,*) "vdw_sqrt_b_ij=", vdw_sqrt_b_ij
c                write(6,*) "vdw_sqrt_a_ii=", vdw_sqrt_a_ii
c                write(6,*) "vdw_sqrt_a_jj=", vdw_sqrt_a_jj
c                write(6,*) "vdw_sqrt_b_ii=", vdw_sqrt_b_ii
c                write(6,*) "vdw_sqrt_b_jj=", vdw_sqrt_b_jj
                return
              endif

              !add LJ potential for this atom-atom pair to running total for symmetry mate pair
              lj_pot = (vdw_sqrt_a_ij/(dist_sq_ij**6))-
     &            (vdw_sqrt_b_ij/(dist_sq_ij**3))
              symm_mate_lj = symm_mate_lj + lj_pot

            enddo
          enddo
        enddo
      enddo

      !
      if (symm_mate_lj .gt. max_lig_lig_vdw) then
        fails_check = .true.
        return
      endif

      fails_check = .false. !all atom pairs checked and are okay
c
c      do tempconfnum_i = 1, db2lig%set_conf_len(set)
c        tempconf_i = db2lig%set_conf(set, tempconfnum_i)
c
c        do tempcoord_i = db2lig%conf_coord(1, tempconf_i),
c     &      db2lig%conf_coord(2, tempconf_i)
c
c          tempatom_i = db2lig%coord_index(2, tempcoord_i)
c          do c = 1, 3
c            xyz_i(c) = db2lig%transfm_coords(c, tempatom_i)
c          enddo
c
c          write(6,*) "passing set,match,conf,atom", set, curmatch,
c     &        tempconf_i, tempatom_i
c          write(6,*) "transfm_coords=", db2lig%transfm_coords(:,
c     &        tempatom_i)
c          write(6,*) "xyz_i=", xyz_i
c          write(6,*) "vdwtype=", db2lig%atom_vdwtype(tempatom_i)
c        enddo
c      enddo
c
      return
      end function set_fails_symmetry_op

      end module check_set_sym

