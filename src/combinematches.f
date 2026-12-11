c this routine looks at every combination of the sphmatches

      subroutine combinematches(sphmatches, nsph, ligsphcoords,
     &        recsphcoords,
     &        disttol, disl, disr,
     &        maxpts, maxcol, maxctr, maxor, maxatmpos, 
     &        minnodes, maxnodes, 
     &        match, 
     &        hash, hashcount)

      use matchtype

      implicit none

c XXX: GFORTRAN needs these to come first
c max parameter inputs, see max.h
      integer maxpts, maxcol, maxctr, maxor, maxatmpos
      integer minnodes, maxnodes !controls how many spheres to use for matching
c first all the inputs
      ! XXX: GFortran complains about 2. being a real
      ! BUG: Changing this probably added a bug!!!!! (TS)
      !integer sphmatches(maxpts*maxpts/2., 2) !1 is rec, 2 is lig, each pair is a pair
      integer sphmatches((maxpts*maxpts/2)+1, 2) !1 is rec, 2 is lig, each pair is a pair
        !of spheres that meet the distance & sometimes color requirements
      integer nsph !how many entries of sphmatches are set
      real ligsphcoords(3, maxpts) !ligand sphere centers
      real recsphcoords(3, maxatmpos) !receptor sphere centers
      real disttol
      real disl(maxpts, maxpts) !distance table for ligand spheres
      real disr(maxpts, maxpts) !distance table for receptor spheres
c outputs!
      type(matcht), intent(inout) :: match
      integer hash(maxor, maxctr) !hash of the spheres for each orientation
      integer hashcount !count of number of things in hash (same as nmatch)
      
c local variables
      integer sphpairs(maxctr, 2)    !put the sphere pairs here lig=1, rec=2
      integer places(maxctr) !where in the list of sphmatches each node is,
       !maxnodes can't be more than maxctr
      integer depth !which node is currently being chosen (2 to maxnodes)
      integer curplace !places(depth), the candidate for the current node
      integer prevnode !counts over the nodes already chosen
      logical distokay !true if the candidate fits all nodes chosen so far
c functions
      logical degeneracycheck !checks hash of lig, rec spheres

c every combination of sphmatches entries 1 < p2 < p3 < ... < pmaxnodes is
c visited in lexicographic order, where entry 1 (the seed pair) is always
c used. A-B, A-C, A-D are valid pairs by construction (sphsfromdists), but
c B-C, B-D, C-D etc. still have to satisfy the distance tolerance.
c
c this is a depth-first search: a node is only extended when it is within
c tolerance of every node already chosen, so whole subtrees of combinations
c that the old exhaustive enumeration tested (and rejected) one by one are
c skipped. the matches produced and their order are identical:
c  -a combination passes iff all its pairs pass, which is exactly what is
c   checked incrementally here.
c  -a partial combination of nodeindex nodes (minnodes <= nodeindex <
c   maxnodes) was saved the first time a full combination containing it was
c   visited, shorter ones first; here it is saved when the search first
c   reaches it, provided a full combination containing it exists.

      if (maxnodes .lt. 2) then
        return
      endif
      if (nsph .lt. maxnodes) then !not enough pairs to build even one
        return                     !full combination, nothing to do
      endif

      !add the original pair first
      sphpairs(1, 1) = sphmatches(1, 1)
      sphpairs(1, 2) = sphmatches(1, 2)
      if (minnodes .le. 1) then !the seed pair on its own is wanted too
        if (degeneracycheck(1, sphpairs, hash, hashcount,
     &         maxpts, maxctr, maxor)) then
          call set_rotation(1, sphpairs,
     &      maxor, maxpts, maxctr, maxatmpos, ligsphcoords,
     &      recsphcoords, match)
        endif
      endif

      depth = 2
      places(2) = 2
      do while (depth .ge. 2)
        curplace = places(depth)
        if (curplace + (maxnodes - depth) .gt. nsph) then
          !no full combination left at this depth, go back up one node
          depth = depth - 1
          if (depth .ge. 2) then
            places(depth) = places(depth) + 1
          endif
          cycle
        endif
        sphpairs(depth, 1) = sphmatches(curplace, 1) !ligsph
        sphpairs(depth, 2) = sphmatches(curplace, 2) !recsph
        distokay = .true.
        do prevnode = 2, depth - 1 !node 1 was checked in sphsfromdists
          if (abs(disl(sphpairs(prevnode, 1), sphpairs(depth, 1)) -
     &            disr(sphpairs(prevnode, 2), sphpairs(depth, 2)))
     &        .gt. disttol) then
            distokay = .false.
            exit
          endif
        enddo
        if (distokay) then
          if (depth .ge. minnodes) then
            !this actually makes the matching sphere transformation & rotation
            !calculation happen, saving it in coml, comr, and rot
            if (degeneracycheck(depth, sphpairs,
     &             hash, hashcount,
     &             maxpts, maxctr, maxor)) then
              call set_rotation(depth, sphpairs,
     &          maxor, maxpts, maxctr, maxatmpos, ligsphcoords,
     &          recsphcoords, match)
            endif
          endif
          if (depth .lt. maxnodes) then !choose the next node
            depth = depth + 1
            places(depth) = curplace + 1
            cycle
          endif
        endif
        places(depth) = curplace + 1 !try the next candidate for this node
      enddo
      return
      end
