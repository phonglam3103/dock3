c----------------------------------------------------------------------
c
c  --calculates force field scores.                      ECMeng  11/91
c  --removed eescore, just calculates van der waal scores
c  --removed all hierarchy stuff from scoring
c  --removed global variables. rgc 12/2011.
c------------------------------------------------------------------------
      module chemscore

      ! XXX: GFortran chokes on this when handling abval_precomp types
      !implicit none
      contains

      subroutine calc_chemscore(atomstart, atomend, 
     &    coord_index, transfm_coords, offset, invgrid, grdpts,
     &    sra, srb, atom_vdwtype,
     &    abval_precomp, ngrd, 
     &    maxatm, maxatmpos, maxtyv, 
     &    vdwasum, vdwbsum, numscored)

      use vdwconsts

c XXX: GFortran needs these first (TS)
c max constants from max.h
      integer, intent(in) :: maxatm !how many atoms max can be in a ligand
      integer, intent(in) :: maxatmpos !how many positions all ligand atoms can take
      integer, intent(in) :: maxtyv !how many vdw atom types there are
c input variables
      integer, intent(in) :: atomstart, atomend !atoms to score
      integer, intent(in) :: coord_index(3, maxatmpos) !coord#, atom#, conf# for each coord
      real, intent(in) :: transfm_coords(3, maxatm) !ligand atoms coordinates moved into bs
      real, intent(in) :: offset(3) !grid xmin, ymin, zmin in angstroms
      real, intent(in) :: invgrid !angstroms per grid
      integer, intent(in) :: grdpts(3) !number of grid points in each dimenion (x,y,z)
      real, intent(in) :: sra(maxtyv), srb(maxtyv) !square roots of vdw parameters per vdwtype
      integer, intent(in) :: atom_vdwtype(maxatm) !the vdw type of each ligand atom
      real, intent(in) :: abval_precomp(2, 8, ngrd) !actual grid values of vdw scores,
          ! precomputed a la the Carchia optimizations
      integer, intent(in) :: ngrd !how many grid points there are, dynamically changes each run
c return values
      real, intent(inout) :: vdwasum, vdwbsum !where to put scores
      integer, intent(inout) :: numscored !keeps track of how many atom positions are evaluated

      real avdw, bvdw
c       avdw: vdw repulsion energy of a ligand atom
c       bvdw: vdw dispersion energy of a ligand atom

      integer :: count, atomindex, array_index
      integer :: nx, ny, nz
      integer :: xstride, ystride, zstride !grid strides, loop invariant
      real :: offx, offy, offz !grid origin, loop invariant
      real :: xtmp, ytmp, ztmp
      real :: xgr, ygr, zgr
      real :: apt, bpt

      vdwasum = 0.0
      vdwbsum = 0.0

c     these do not change across atoms; keep them out of the loop so the
c     index arithmetic is two multiply-adds per atom
      xstride = 1
      ystride = grdpts(1)
      zstride = grdpts(1) * grdpts(2)
      offx = offset(1)
      offy = offset(2)
      offz = offset(3)

c     one atom position at a time. the atoms are summed in the same order
c     as before, so the result is bit-for-bit the same; the 8-atom blocking
c     this replaces spilled its gathered coefficients to 128 floats of
c     scratch per block, which cost more than it saved.
      do count = atomstart, atomend
        atomindex = coord_index(2, count)

c       position in grid units, and the cell it falls in
        xtmp = (transfm_coords(1, atomindex) - offx) * invgrid
        ytmp = (transfm_coords(2, atomindex) - offy) * invgrid
        ztmp = (transfm_coords(3, atomindex) - offz) * invgrid

        nx = int(xtmp)
        ny = int(ytmp)
        nz = int(ztmp)

        xgr = xtmp - float(nx)
        ygr = ytmp - float(ny)
        zgr = ztmp - float(nz)

        array_index = zstride*nz + ystride*ny + xstride*nx + 1

c       trilinear interpolation, factorized so it runs as multiply-adds
        apt = zgr * (ygr * (xgr * abval_precomp(AVAL_INDEX, 1,
     &          array_index) + abval_precomp(AVAL_INDEX, 4,
     &          array_index)) + (xgr * abval_precomp(AVAL_INDEX, 3,
     &          array_index) + abval_precomp(AVAL_INDEX, 7,
     &          array_index))) + (ygr * (xgr *
     &          abval_precomp(AVAL_INDEX, 2, array_index) +
     &          abval_precomp(AVAL_INDEX, 6, array_index)) + (xgr *
     &          abval_precomp(AVAL_INDEX, 5, array_index) +
     &          abval_precomp(AVAL_INDEX, 8, array_index)))

        bpt = zgr * (ygr * (xgr * abval_precomp(BVAL_INDEX, 1,
     &          array_index) + abval_precomp(BVAL_INDEX, 4,
     &          array_index)) + (xgr * abval_precomp(BVAL_INDEX, 3,
     &          array_index) + abval_precomp(BVAL_INDEX, 7,
     &          array_index))) + (ygr * (xgr *
     &          abval_precomp(BVAL_INDEX, 2, array_index) +
     &          abval_precomp(BVAL_INDEX, 6, array_index)) + (xgr *
     &          abval_precomp(BVAL_INDEX, 5, array_index) +
     &          abval_precomp(BVAL_INDEX, 8, array_index)))

        vdwasum = vdwasum + sra(atom_vdwtype(atomindex)) * apt
        vdwbsum = vdwbsum + srb(atom_vdwtype(atomindex)) * bpt
      enddo

      numscored = numscored + 1
      return
      end subroutine calc_chemscore

      end module chemscore

