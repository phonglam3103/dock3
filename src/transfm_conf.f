c translates/rotates one conf into position
      module transfm_conf
 
      implicit none
      contains      

      subroutine run_transfm_conf(conf, curmatch, db2lig,
     &    match, maxor)

      use matchtype
      use db2type

      integer, intent(in) :: conf !input conformation
      integer, intent(in) :: curmatch !which match of trans/rots to do
      type(db2), intent(inout) :: db2lig !ligand information
      type(matcht), intent(in) :: match
c max parameters, see max.h
      integer, intent(in) :: maxor !the size of many arrays that store information about
                    !orientations, is checked several times

      integer tempcoord, tempatom !used to find the right place to put things
      integer count !from 1 to 3 for x to z

      !put coords from this conf into transfm_coords
      do tempcoord = db2lig%conf_coord(1, conf), 
     &     db2lig%conf_coord(2, conf)
        tempatom = db2lig%coord_index(2, tempcoord)
        do count = 1, 3
          db2lig%transfm_coords(count, tempatom) = 
     &        match%comr(count, curmatch) + 
     &        match%rot(count, 1, curmatch) * 
     &         (db2lig%coords(1, tempcoord) - match%coml(1, curmatch)) +
     &        match%rot(count, 2, curmatch) * 
     &         (db2lig%coords(2, tempcoord) - match%coml(2, curmatch)) +
     &        match%rot(count, 3, curmatch) * 
     &         (db2lig%coords(3, tempcoord) - match%coml(3, curmatch))
        enddo
      enddo
      !all coords for this conf have been transformed and put in transfm_coords
      return
      end subroutine run_transfm_conf

c translates/rotates one conf into position and reports whether any of its
c atoms landed outside the grids. same two steps as run_transfm_conf
c followed by atom_out_of_grids, done in one pass over the atoms instead of
c two: this runs once per conformation per orientation, so the second walk
c over coord_index and transfm_coords was worth removing. every atom is
c still transformed, exactly as before, even once one is known to be out.
      function transfm_conf_in_grids(conf, curmatch, db2lig,
     &    match, maxor, allminlimits, allmaxlimits) result(conf_out)

      use matchtype
      use db2type

      integer, intent(in) :: conf !input conformation
      integer, intent(in) :: curmatch !which match of trans/rots to do
      type(db2), intent(inout) :: db2lig !ligand information
      type(matcht), intent(in) :: match
      integer, intent(in) :: maxor !the size of many arrays that store
                    !information about orientations
      real, intent(in), dimension(3) :: allminlimits, allmaxlimits !grid limits

      logical :: conf_out !.true. if any atom is outside any grid

      integer tempcoord, tempatom !used to find the right place to put things
      integer count !from 1 to 3 for x to z
      real xyz !the transformed coordinate just computed

      conf_out = .false.
      do tempcoord = db2lig%conf_coord(1, conf),
     &     db2lig%conf_coord(2, conf)
        tempatom = db2lig%coord_index(2, tempcoord)
        do count = 1, 3
          xyz = match%comr(count, curmatch) +
     &        match%rot(count, 1, curmatch) *
     &         (db2lig%coords(1, tempcoord) - match%coml(1, curmatch)) +
     &        match%rot(count, 2, curmatch) *
     &         (db2lig%coords(2, tempcoord) - match%coml(2, curmatch)) +
     &        match%rot(count, 3, curmatch) *
     &         (db2lig%coords(3, tempcoord) - match%coml(3, curmatch))
          db2lig%transfm_coords(count, tempatom) = xyz
          if (xyz .lt. allminlimits(count)) then
            conf_out = .true.
          endif
          if (xyz .gt. allmaxlimits(count)) then
            conf_out = .true.
          endif
        enddo
      enddo
      return
      end function transfm_conf_in_grids

      end module transfm_conf
