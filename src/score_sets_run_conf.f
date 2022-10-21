c just score the conformations directly, no hierarchy, no tree necessary
c this is the most complex subroutine, since it deals with clouds/clusters
c and flexible receptor scoring
      module score_sets_run_conf
 
      implicit none
      contains

      subroutine calc_score_sets_run_conf(current_match, dock_status,
     &    setstart, setend, db2lig, options0, ligscore, ligscoreeach, 
     &    grids0, vdwmap0, phimap0, recdes0, ligdes0, gist0, solvmap0,
     &    rec_des_r0, match,
     &    allminlimits, allmaxlimits,
     &    sra, srb, 
     &    maxor, maxconfs, maxsets, maxatm, maxatmpos,
     &    maxtyv)
 
      use status
      use db2type
      use optionstype
      use ligscoretype
      use gridstype
      use phimaptype
      use gisttype
      use solvmaptype
      use transfm_conf
      use vdwmaptype
      use matchtype
      use doall_conf
      use filenums

c constants, set in max.h and passed in
      integer, intent(in) :: maxor !the size of many arrays that store information about
                    !orientations, is checked several times
      integer, intent(in) :: maxconfs !the size of any array having to do with conformations
      integer, intent(in) :: maxsets !how many max sets can be in a ligand file
      integer, intent(in) :: maxatm !how many atoms max can be in a ligand
      integer, intent(in) :: maxatmpos !how many positions all ligand atoms can take
      integer, intent(in) :: maxtyv !how many vdw atom types there are
c variables
      integer, intent(in) :: current_match !which match number this orientation is from
      integer, intent(inout) :: dock_status !dock_status is a enumerated type, see status.h
      integer, intent(in) :: setstart, setend !controls only doing a certain number of sets
      type(db2), intent(inout) :: db2lig !ligand information
      type(options), intent(in) :: options0 !useful options
      type(ligscoret), intent(inout) :: ligscore
      type(ligscoret), intent(inout) :: ligscoreeach
      type(flexgrids), intent(inout) :: grids0 !precomp values
      type(vdwmap), intent(in) :: vdwmap0
      type(phimap), intent(in) :: phimap0, recdes0, ligdes0
      type(gistparm), intent(in) :: gist0, rec_des_r0
      type(solvmap), intent(in) :: solvmap0
      type(matcht), intent(in) :: match
      real, intent(in), dimension(3) :: allminlimits, allmaxlimits !grid limits in xyz
      real, intent(in), dimension(maxtyv) :: sra, srb !square roots of vdw parameters per vdwtype

      integer :: maingrid, flexgrid !which grid to use
      integer :: tempset !keeps track of which set we are scoring
      integer :: loopconf, tempconf, tempconfnum, oriconf !keeps track of which conf we are scoring, oriconf is the origin conformation, which conf preseids the current conf
      integer :: bestset !keeps track of the best set in terms of energy
      integer :: set_status !status.h status of the current set
      integer :: place_to_save !insertion point into list
      !not accessed outside of this function so made here
      logical, dimension(maxsets, options0%total_receptors) :: goodset !for each set overall, used for flexible receptor
      logical :: goodwhole
      logical :: onegood = .false. ! look to see if none are good. 
      real, dimension(maxsets, grids0%total_combinations) :: 
     &     wholevs, wholees, wholegi, wholeas, wholeps, 
     &     wholeds,wholerd, wholehs, wholers, wholescore !score for all the grids (or just 1 if only 1) 
      real, dimension(maxsets, options0%total_receptors) :: 
     &    setvs, setes, setgi, setas, 
     &    setps, setds, setrd, seths, setscore !scores per set (whole position)
      real, dimension(maxconfs, options0%total_receptors) :: 
     &    confvs, confes,confgi,confas,  !one for each scoring function except
     &    confps, confds, confrd, confhs !internal energy and receptor
      !energy do not have a per-conformation score
      integer, dimension(maxconfs, options0%total_receptors) :: 
     &    conf_status !track status of each conf
      character (len=255) :: reccode
      integer, dimension(grids0%group_len) :: temp_combo !list of grids
      integer :: temp_combo_num !temporary counter for combinations
      integer :: tempcoord,tempatom,count
c     ! this will store the list grid point already asigned to the molecule 
c     integer,dimension(options0%total_receptors,10000) :: gistgridindex
      integer,dimension(5000,db2lig%total_confs,
     &     options0%total_receptors) :: 
     &     gistgridindex
c     integer,dimension(100000) :: gistgridindex_cur_rec
      integer,dimension(db2lig%total_confs,
     &    options0%total_receptors) :: lengistgi ! this is the curent length of list grid point already asigned to the molecule
c     just for debugging, jklyu, 2019.03.28
      character (len=*), parameter :: PDBFORM =
     &  '(A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,3F8.3,2F6.2,11X,A2,A2)'
      integer :: atomcount,conf,confcount
      integer atomcoord!used to find the right place to put things

      logical logged_tconf, logged_oconf

      maingrid = grids0%group_part(1, 1) !do the invariant or only grid first

c     intialize to zero the lenth of the gist index list.  
      do tempconf = 1, db2lig%total_confs ! loop over all 
        lengistgi(tempconf,maingrid) = 0
        if (options0%flexible_receptor) then !
          do flexgrid = 2, options0%total_receptors !
             lengistgi(tempconf,flexgrid) = 0
          enddo
        endif
      enddo
      !first do the first conf, which is rigid component
      !tempconf = 1 ! db2lig%conf_sorted(1) will equal 1
      tempconf = db2lig%conf_sorted(1) ! may not equal 1
c     write(*,*) "starting tempconf = ", tempconf
      !gistgridindex_cur_rec = gistgridindex(:,maingrid)
c      write(6,*) "I AM in score_sets"
c      write(6,*) "conf_status before is",conf_status(tempconf, maingrid)
      call doflush(6)
      conf_status(tempconf, maingrid) = 
     &    run_conf(tempconf, current_match,
     &    db2lig, options0, grids0, maingrid,
     &    vdwmap0, phimap0, recdes0, ligdes0, gist0, solvmap0,
     &    rec_des_r0, match,
     &    confvs(tempconf, maingrid), 
     &    confes(tempconf, maingrid), 
     &    confgi(tempconf, maingrid), 
     &    confas(tempconf, maingrid), 
     &    confps(tempconf, maingrid), 
     &    confds(tempconf, maingrid),
     &    confrd(tempconf, maingrid),
     &    confhs(tempconf, maingrid),
     &    allminlimits, allmaxlimits,
     &    sra, srb, 
     &    maxor, maxconfs, maxatm, maxatmpos, maxtyv, 
c    &    ligscore%numscored, gistgridindex_cur_rec,
c    &    ligscore%numscored, gistgridindex(:,tempconf,maingrid),
c    &    lengistgi(tempconf,maingrid))
     &    ligscore%numscored,
     &    gistgridindex(:,tempconf,
     &        maingrid),
     &    lengistgi(tempconf,maingrid),
     &    gistgridindex(:,
     &        db2lig%conf_conection(tempconf),
     &        maingrid),
     &    lengistgi(db2lig%conf_conection(tempconf),
     &        maingrid))


c      write(6,*) "conf_status after is", conf_status(tempconf, maingrid)
c      just for debugging turn off the rigidbump check
      if ((conf_status(tempconf, maingrid) .ne. ALLOKAY) .or. 
     &    (confvs(tempconf, maingrid) .gt. 
     &    options0%bmpvdwrigid)) then
        dock_status = BUMPED !the new version of bumping, rely on the vdw score
      else !the rigid component isn't terrible, go ahead and score
        if ((setstart .eq. 1) .and. 
     &      (setend .eq. db2lig%total_sets)) then
          !not doing clouds, just do all confs at once, we'll need them all
          do loopconf = 2, db2lig%total_confs !do all other confs
            !for tempconf, rotate atoms in that conf in place. score them.
            !save scores to confes, ..vs, ..ps, ..as
            !gistgridindex_cur_rec = gistgridindex(:,maingrid)
            tempconf = db2lig%conf_sorted(loopconf)
            oriconf = db2lig%conf_conection(tempconf) 
c           write(*,*) loopconf, "->", tempconf,
c    &                 "->", oriconf
            call doflush(OUTDOCK)
            if (tempconf.eq.0) then
               if (.not. logged_tconf) then ! really annoying when OUTDOCK is cluttered with things like this
                    write(*,*) "total_confs =", db2lig%total_confs
                    write(*,*) "Warning. tempconf = 0"
                    write(*,*) loopconf, "->", tempconf,
     &                 "->", oriconf
                    call doflush(OUTDOCK)
                    logged_tconf = .true.
               endif
               
               tempconf = loopconf
            else if (oriconf.eq.0) then
               if (.not. logged_oconf) then
                    write(*,*) "Warning. oriconf=0"
                    write(*,*) loopconf, "->", tempconf,
     &                 "->", oriconf
                    call doflush(OUTDOCK)
                    logged_oconf = .true.
               endif
               oriconf = tempconf
            endif
            
            conf_status(tempconf, maingrid) = run_conf(
     &          tempconf, current_match,
     &          db2lig, options0, grids0, maingrid,
     &          vdwmap0, phimap0, recdes0, ligdes0, gist0, solvmap0, 
     &          rec_des_r0, match,
     &          confvs(tempconf, maingrid), 
     &          confes(tempconf, maingrid), 
     &          confgi(tempconf, maingrid), 
     &          confas(tempconf, maingrid), 
     &          confps(tempconf, maingrid), 
     &          confds(tempconf, maingrid),
     &          confrd(tempconf, maingrid),
     &          confhs(tempconf, maingrid),
     &          allminlimits, allmaxlimits,
     &          sra, srb, 
     &          maxor, maxconfs, maxatm, maxatmpos, maxtyv, 
c    &          ligscore%numscored,gistgridindex_cur_rec,
c    &          ligscore%numscored,gistgridindex(:,tempconf,maingrid),
c    &          lengistgi(tempconf,maingrid))
     &          ligscore%numscored,
     &          gistgridindex(:,tempconf,
     &              maingrid),
     &          lengistgi(tempconf,maingrid),
     &          gistgridindex(:,
c    &              db2lig%conf_conection(tempconf),
     &              oriconf,
     &              maingrid),
c    &          lengistgi(db2lig%conf_conection(tempconf),
     &          lengistgi(oriconf,
     &              maingrid))

          enddo
          if (options0%flexible_receptor) then !may want to score more
            do loopconf = 1, db2lig%total_confs !do all other confs
              tempconf = db2lig%conf_sorted(loopconf)
c              write(*,*) "tempconf (sorted) = ",tempconf
c     &                  ,"loopconf = ", loopconf      
              if (conf_status(tempconf, maingrid) .eq. ALLOKAY) then
                do flexgrid = 2, options0%total_receptors !all other recs
                  !gistgridindex_cur_rec = gistgridindex(:,flexgrid)
                  conf_status(tempconf, flexgrid) = run_conf(
     &                tempconf, current_match,
     &                db2lig, options0, grids0, flexgrid,
     &                vdwmap0, phimap0, recdes0, ligdes0, gist0,
     &                solvmap0, rec_des_r0, match,
     &                confvs(tempconf, flexgrid), 
     &                confes(tempconf, flexgrid), 
     &                confgi(tempconf, flexgrid), 
     &                confas(tempconf, flexgrid), 
     &                confps(tempconf, flexgrid), 
     &                confds(tempconf, flexgrid),
     &                confrd(tempconf, flexgrid),
     &                confhs(tempconf, flexgrid),
     &                allminlimits, allmaxlimits,
     &                sra, srb, 
     &                maxor, maxconfs, maxatm, maxatmpos, maxtyv, 
c    &                ligscore%numscored,gistgridindex_cur_rec,
     &                ligscore%numscored,gistgridindex(:,tempconf,
     &                    flexgrid),
     &                lengistgi(tempconf,flexgrid),
     &                gistgridindex(:,
     &                    db2lig%conf_conection(tempconf),
     &                    flexgrid),
     &                lengistgi(db2lig%conf_conection(tempconf),
     &                    flexgrid))
                enddo
              endif
            enddo
          endif
          !all conformations have been scored if possible
        else !we only need some of them.. don't do unnecessary work
          !only do for necessary confs, so mark all as undone for now
          do loopconf = 2, db2lig%total_confs !do all other confs
            tempconf = db2lig%conf_sorted(loopconf)
            do flexgrid = 1, options0%total_receptors !for all of them
              conf_status(tempconf, flexgrid) = NOTCHECKED !set to this, check later
            enddo
          enddo
        endif
      endif
      return
      end subroutine calc_score_sets_run_conf

      end module score_sets_run_conf

