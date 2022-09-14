      module check_conf_sym


      implicit none
      contains

c checks pairwise AB Lennard Jones vdW interaction energies of every
c pair of atoms in pre- and post-symmetry op confs.
c returns .true. immediately if any pair is above the threshold energy.
c returns .false. if all pass.
      function conf_fails_symmetry_op(conf, db2lig, sym_alpha,
     &    maxtyv, sra, srb) result(conf_out)

      use db2type

      integer, intent(in) :: conf
      type(db2), intent(in) :: db2lig !ligand information
      real, intent(in) :: sym_alpha !control parameter for magnitude of LJ potential well (epsilon)
      integer, intent(in) :: maxtyv !how many vdw atom types there are
      real, intent(in) :: sra(maxtyv), srb(maxtyv) !square roots of vdw types

      ! XXX: Doesn't play nice with GFortran (TS)
      !logical, intent(out) :: conf_out
      logical :: conf_out

      real, dimension(3, 3) :: rot_mat !symmetry op rotation matrix
      real, dimension(3) :: transl_vec !symmetry op translation vector

      real r_thresh !value of r below which sym check fails

      real r_0 !value of r that minimizes LJ potential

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

      do tempcoord_j = db2lig%conf_coord(1, conf),
     &    db2lig%conf_coord(2, conf)

        tempatom_j = db2lig%coord_index(2, tempcoord_j)
        do count = 1, 3
          xyz_j_pre_sym(count) = db2lig%transfm_coords(count, 
     &      tempatom_j)
        enddo

        !apply symmetry operation to atom
        do count = 1, 3
          xyz_j_post_sym(count) = dot_product(xyz_j_pre_sym, 
     &      rot_mat(count, :)) + transl_vec(count)
        enddo

        do tempcoord_i = db2lig%conf_coord(1, conf),
     &      db2lig%conf_coord(2, conf)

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
     &        - xyz_j_post_sym(count))**2
          enddo
          dist_ij = sqrt(dist_ij)

          !get r_thresh
          r_0 = (2.*vdw_sqrt_a_ij/vdw_sqrt_b_ij)**(1./6.)
          r_thresh = r_0 / ((1.+sqrt(1.-sym_alpha))**(1./6.))

          !sym check
          if (dist_ij .lt. r_thresh) then !sym fail
            conf_out = .true. !short circuit out of loop
            return
          else
            do tempcoord_j = db2lig%conf_coord(1, conf),
     &        db2lig%conf_coord(2, conf)

              tempatom_j = db2lig%coord_index(2, tempcoord_j)
              do count = 1, 3
                xyz_j_pre_sym(count) = db2lig%transfm_coords(count,
     &            tempatom_j)
              enddo

              !apply symmetry operation to atom
              do count = 1, 3
                xyz_j_post_sym(count) = dot_product(xyz_j_pre_sym,
     &            rot_mat(count, :)) + transl_vec(count)
              enddo

              do tempcoord_i = db2lig%conf_coord(1, conf),
     &            db2lig%conf_coord(2, conf)

                tempatom_i = db2lig%coord_index(2, tempcoord_i)
                do count = 1, 3
                  xyz_i(count) = db2lig%transfm_coords(count, 
     &              tempatom_i)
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

                !get r_thresh
                r_0 = (2.*vdw_sqrt_a_ij/vdw_sqrt_b_ij)**(1./6.)
                r_thresh = r_0 / ((1.+sqrt(1.-sym_alpha))**(1./6.))
                write(6,*), "conf=", conf
                write(6,*), "db2lig%conf_coord(1, conf)",
     &            db2lig%conf_coord(1, conf)
                write(6,*), "db2lig%conf_coord(2, conf)",
     &            db2lig%conf_coord(2, conf)
                write(6,*), "atom_i=", tempatom_i
                write(6,*), "atom_j=", tempatom_j
                write(6,*), "atom_i_vdw_type=",
     &            db2lig%atom_vdwtype(tempatom_i)
                write(6,*), "atom_j_vdw_type=",
     &            db2lig%atom_vdwtype(tempatom_j)
                write(6,*), "vdw_sqrt_a_ii=", vdw_sqrt_a_ii
                write(6,*), "vdw_sqrt_b_ii=", vdw_sqrt_b_ii
                write(6,*), "vdw_sqrt_a_jj=", vdw_sqrt_a_jj
                write(6,*), "vdw_sqrt_b_jj=", vdw_sqrt_b_jj
                write(6,*), "vdw_sqrt_a_ij=", vdw_sqrt_a_ij
                write(6,*), "vdw_sqrt_b_ij=", vdw_sqrt_b_ij
                write(6,*), "dist_ij=", dist_ij
                write(6,*), "r_0=", r_0
                write(6,*), "r_thresh=", r_thresh
                write(6,*), "sym_fail=", conf_out
              enddo
            enddo
            return
          endif
        enddo
      enddo
      conf_out = .false. !all atom pairs checked and are okay
      return
      end function conf_fails_symmetry_op

      end module check_conf_sym

