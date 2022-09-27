      module check_set_sym


      implicit none
      contains

c checks pairwise AB Lennard Jones vdW interaction energies of every
c pair of atoms in pre- and post-symmetry op sets.
c returns .true. immediately if any pair is above the threshold energy.
c returns .false. if all pass.
      function set_fails_symmetry_op(set, db2lig, sym_alpha,
     &    maxtyv, sra, srb) result(fails_check)

      use db2type

      integer, intent(in) :: set
      type(db2), intent(in) :: db2lig !ligand information
      real, intent(in) :: sym_alpha !control parameter for magnitude of LJ potential well (epsilon)
      integer, intent(in) :: maxtyv !how many vdw atom types there are
      real, intent(in) :: sra(maxtyv), srb(maxtyv) !square roots of vdw types

      ! XXX: Doesn't play nice with GFortran (TS)
      !logical, intent(out) :: fails_check
      logical :: fails_check

      real, dimension(3, 3) :: rot_mat !symmetry op rotation matrix
      real, dimension(3) :: transl_vec !symmetry op translation vector

      real dist_thresh !distance below which sym check fails

      real dist_0 !distance that minimizes LJ potential

      integer tempconfnum_i, tempconfnum_j
      integer tempconf_i, tempconf_j
      integer tempcoord_i, tempcoord_j, tempatom_i, tempatom_j
      integer count ! 1,2,3 (x,y,z)
      real xyz_i(3), xyz_j_pre_sym(3), xyz_j_post_sym(3) !location for each atom, pre- & post-sym
      real vdw_sqrt_a !vdW square root A for each atom pair
      real vdw_sqrt_b !vdW square root B for each atom pair
      real vdw_sqrt_a_ii, vdw_sqrt_b_ii
      real vdw_sqrt_a_jj, vdw_sqrt_b_jj
      real vdw_sqrt_a_ij, vdw_sqrt_b_ij

      real dist_ij

      rot_mat = transpose(reshape((/ 
     &  1., 0.019, 0.,
     &  -0.019, 1., 0.,
     &  0., 0., 1.
     &  /), shape(rot_mat)))
      transl_vec = (/ -2.238, 2.266, 4.747 /)

      do tempconfnum_j = 1, db2lig%set_conf_len(set)
        tempconf_j = db2lig%set_conf(set, tempconfnum_j)

        do tempcoord_j = db2lig%conf_coord(1, tempconf_j),
     &      db2lig%conf_coord(2, tempconf_j)

          tempatom_j = db2lig%coord_index(2, tempcoord_j)
          do count = 1, 3
            xyz_j_pre_sym(count) = db2lig%transfm_coords(count,
     &          tempatom_j)
          enddo

          !apply symmetry operation to atom
          do count = 1, 3
            xyz_j_post_sym(count) = dot_product(xyz_j_pre_sym,
     &          rot_mat(count, :)) + transl_vec(count)
          enddo

          do tempconfnum_i = 1, db2lig%set_conf_len(set)
            tempconf_i = db2lig%set_conf(set, tempconfnum_i)

            do tempcoord_i = db2lig%conf_coord(1, tempconf_i),
     &          db2lig%conf_coord(2, tempconf_i)

              tempatom_i = db2lig%coord_index(2, tempcoord_i)
              do count = 1, 3
                xyz_i(count) = db2lig%transfm_coords(count, tempatom_i)
              enddo

              vdw_sqrt_a_ii = sra(db2lig%atom_vdwtype(tempatom_i))
              vdw_sqrt_b_ii = srb(db2lig%atom_vdwtype(tempatom_i))

              vdw_sqrt_a_jj = sra(db2lig%atom_vdwtype(tempatom_j))
              vdw_sqrt_b_jj = srb(db2lig%atom_vdwtype(tempatom_j))

              vdw_sqrt_a_ij = vdw_sqrt_a_ii * vdw_sqrt_a_jj
              vdw_sqrt_b_ij = vdw_sqrt_b_ii * vdw_sqrt_b_jj

              !get euclidean distance between pre- and post-sym atoms
              dist_ij = 0.
              do count = 1, 3
                dist_ij = dist_ij + (xyz_i(count)
     &              - xyz_j_post_sym(count))**2
              enddo
              dist_ij = sqrt(dist_ij)

              !get dist_thresh
              dist_0 = (2.*vdw_sqrt_a_ij/vdw_sqrt_b_ij)**(1./6.)
              dist_thresh = dist_0 / ((1.+sqrt(1.-sym_alpha))**(1./6.))

              !sym check
              if (dist_ij .lt. dist_thresh) then !sym fail
                fails_check = .true. !short circuit out of loop
                return
              endif
            enddo
          enddo
        enddo
      enddo
      fails_check = .false. !all atom pairs checked and are okay
      return
      end function set_fails_symmetry_op

      end module check_set_sym

