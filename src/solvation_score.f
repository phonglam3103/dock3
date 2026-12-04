      module solvation_score

      implicit none
      contains

c----------------------------------------------------------------------
c  Prorate desolvation using vol. occluded by receptor
c-----------------------------------------------------------------------
      subroutine calc_solvation_score(atomstart, atomend,
     &    atom_vdwtype, atom_polsolv, atom_apolsolv, coord_index, 
     &    transfm_coords, sperang, smax, scadif, 
     &    solgrd_precomp, hsolgrd_precomp, hsolflag, ldesolv,
     &    maxatm, maxatmpos,
     &    solvp, solva)
      
c XXX: GFortran needs this to come first (TS)
c maximum values, from max.h
      integer, intent(in) :: maxatm !how many atoms are in the ligand
      integer, intent(in) :: maxatmpos !max number of positions all atoms can take
c input values
      integer, intent(in) :: atomstart, atomend !which atoms to calculate
      integer, intent(in) :: atom_vdwtype(maxatm) !atom dock vdw type
      real, intent(in) :: atom_polsolv(maxatm) !atom polar solvation
      real, intent(in) :: atom_apolsolv(maxatm) !atom apolar solvation
      integer, intent(in) :: coord_index(3, maxatmpos) !coord#, atom#, conf# for each coord
      real, intent(in) :: transfm_coords(3, maxatm) !ligand atoms coordinates moved into bs
      integer, intent(in) :: sperang ! grid points/angstrom for desolvation grid.
      real, intent(in) :: smax(3) !maximum real space xyz values
      integer, intent(in) :: scadif(3) !dimensions of the solvation grid
      real, intent(in) :: solgrd_precomp(8, 
     &    0:scadif(1), 0:scadif(2), 0:scadif(3))
      real, intent(in) :: hsolgrd_precomp(8, 
     &    0:scadif(1), 0:scadif(2), 0:scadif(3))
      logical, intent(in) :: hsolflag !whether or not there is a separate hydrogen solvmap
      integer, intent(in) :: ldesolv !0 = none, 1 = full, 2 = partial
c return values
      real, intent(inout) :: solvp, solva !polar and apolar desolvation

      real    volocl ! % desolvation based on sol. volume occluded by receptor.

c     use precomputed values, removed hierarchy knowledge
c     REMOVED OUTSIDE GRID CHECKS

      integer :: atomindex, count, nx, ny, nz
      real :: slx, sly, slz
      real :: xgr, ygr, zgr
      real :: voloccl !occlusion at this atom

c     use precomputed values, removed hierarchy knowledge
c     REMOVED OUTSIDE GRID CHECKS

      volocl = 0.
      if (ldesolv .eq. 0) then
        volocl = 0. !no ligand desolvation at all
      else if (ldesolv .eq. 1) then
        volocl = 1. !full ligand desolvation
      endif !otherwise ldesolv = 2, so use partial
      solvp = 0.0
      solva = 0.0

c     one atom position at a time, in the same order as before, so the sums
c     come out bit-for-bit the same; the 8-atom blocking this replaces wrote
c     its gathered coefficients out to scratch arrays, which cost more than
c     the gather saved.
      do count = atomstart, atomend
        atomindex = coord_index(2, count)

        if (ldesolv .eq. 2) then !partial, read the occlusion off the grid
          slx = smax(1) - transfm_coords(1, atomindex) * float(sperang)
          sly = smax(2) - transfm_coords(2, atomindex) * float(sperang)
          slz = smax(3) - transfm_coords(3, atomindex) * float(sperang)

          nx = int(slx)
          ny = int(sly)
          nz = int(slz)

          xgr = slx - float(nx)
          ygr = sly - float(ny)
          zgr = slz - float(nz)

          if (hsolflag .and. ((atom_vdwtype(atomindex) .eq. 6) .or.
     &        (atom_vdwtype(atomindex) .eq. 7))) then !hydrogen atom
            voloccl = zgr * (ygr * (xgr * hsolgrd_precomp(1,nx,ny,nz) +
     &          hsolgrd_precomp(4,nx,ny,nz)) +
     &          (xgr * hsolgrd_precomp(3,nx,ny,nz) +
     &          hsolgrd_precomp(7,nx,ny,nz))) +
     &          (ygr * (xgr * hsolgrd_precomp(2,nx,ny,nz) +
     &          hsolgrd_precomp(6,nx,ny,nz)) +
     &          (xgr * hsolgrd_precomp(5,nx,ny,nz) +
     &          hsolgrd_precomp(8,nx,ny,nz)))
          else !heavy atom
            voloccl = zgr * (ygr * (xgr * solgrd_precomp(1,nx,ny,nz) +
     &          solgrd_precomp(4,nx,ny,nz)) +
     &          (xgr * solgrd_precomp(3,nx,ny,nz) +
     &          solgrd_precomp(7,nx,ny,nz))) +
     &          (ygr * (xgr * solgrd_precomp(2,nx,ny,nz) +
     &          solgrd_precomp(6,nx,ny,nz)) +
     &          (xgr * solgrd_precomp(5,nx,ny,nz) +
     &          solgrd_precomp(8,nx,ny,nz)))
          endif

          if (voloccl .ge. 1.0) then
            voloccl = 1.0
          elseif (voloccl .lt. 0.0) then
            voloccl = 0.0
          endif
        else ! ldesolv is 0 or 1, the same value for every atom
          voloccl = volocl
        endif

        solvp = solvp - (atom_polsolv(atomindex) * voloccl)
        solva = solva - (atom_apolsolv(atomindex) * voloccl)
      enddo

      return
      end subroutine calc_solvation_score

      end module solvation_score
