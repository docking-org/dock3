      module check_conf_sym


      implicit none
      contains

c checks pairwise AB Lennard Jones vdW interaction energies of every
c pair of atoms in pre- and post-symmetry op confs.
c returns .true. immediately if any pair is above the threshold energy.
c returns .false. if all pass.
      function conf_fails_symmetry_op(conf, db2lig,
     &    maxtyv, sra, srb) result(conf_out)

      use db2type

      integer, intent(in) :: conf
      type(db2), intent(in) :: db2lig !ligand information
      integer, intent(in) :: maxtyv !how many vdw atom types there are
      real, intent(in) :: sra(maxtyv), srb(maxtyv) !square roots of vdw types

      ! XXX: Doesn't play nice with GFortran (TS)
      !logical, intent(out) :: conf_out
      logical :: conf_out

      real, dimension(3, 3) :: rot_mat !symmetry op rotation matrix
      real, dimension(3) :: transl_vec !symmetry op translation vector

      real energy_thresh !max energy beyond which sym op is considered failed

      integer tempcoord_i, tempcoord_j, tempatom_i, tempatom_j
      integer count ! 1,2,3 (x,y,z)
      real xyz_i(3), xyz_j_pre_sym(3), xyz_j_post_sym(3) !location for each atom, pre- & post-sym
      real vdw_sqrt_a !vdW square root A for each atom pair
      real vdw_sqrt_b !vdW square root B for each atom pair
      real vdw_sqrt_a_ii, vdw_sqrt_b_ii
      real vdw_sqrt_a_jj, vdw_sqrt_b_jj
      real vdw_sqrt_a_ij, vdw_sqrt_b_ij

      real dist_ij

      real repulsion_ij, attraction_ij, energy_ij ! energy terms for each atom pair

      rot_mat = transpose(reshape((/ 
     &  1, 0.019, 0, 
     &  -0.019, 1, 0, 
     &  0, 0, 1 
     &  /), shape(rot_mat)))
      transl_vec = (/ -2.238, 2.266, 4.747 /)

      energy_thresh = 0.0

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
          dist_ij = 0.0
          do count = 1, 3
            dist_ij = dist_ij + (xyz_i(count) 
     &        - xyz_j_post_sym(count))**2
          enddo
          dist_ij = sqrt(dist_ij)

          repulsion_ij = vdw_sqrt_a_ij / (dist_ij**12)
          attraction_ij = vdw_sqrt_b_ij / (dist_ij**6)
          energy_ij = repulsion_ij - attraction_ij

          if (energy_ij .ge. energy_thresh) then !sym fail
            conf_out = .true. !short circuit out of loop
            return
          endif
        enddo
      enddo
      conf_out = .false. !all atom pairs checked and are okay
      return
      end function conf_fails_symmetry_op

      end module check_conf_sym

