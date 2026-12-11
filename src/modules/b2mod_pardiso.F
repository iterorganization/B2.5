      module b2mod_pardiso
      use b2mod_types
      use b2mod_openmp, only: b2prof_state   !! timer
      use b2mod_ma28_for_us !! the storage of the matrix in triplet format is in this module....perhaps move later on
      implicit none

C  Reuse of the PARDISO analysis (phase 11) between calls with the same
C  matrix name (one entry per equation and species, e.g. b2usco_003).
C  Switches (b2mod_switches, set in b2mn.dat):
C  b2uxus_pardiso_reuse = 0 restores the original behaviour (full
C  analysis, factorisation, solve and release at every call); default 1.
C  b2uxus_pardiso_reanal = N forces a new analysis every N uses (default 0:
C  only when the sparsity pattern changes, pivots were perturbed, or
C  the residual check after the solve fails).
      integer, parameter :: npd_max = 1024
      type pd_entry
        character(len=64) :: key = ' '
        integer :: n = 0, nz = 0, nuse = 0
        logical :: reanal = .true.
        integer(kind=I8) :: pt(64)
        integer :: iparm(64)
        integer, allocatable :: ia(:), ja(:)
      end type pd_entry
      type(pd_entry), save :: pd_cache(npd_max)
      integer, save :: pd_ncache = 0, pd_mode = -1, pd_reanal_every = 0
      integer, save :: pd_opt_reuse = 1, pd_opt_reanal = 0
      integer, save :: pd_nanal = 0, pd_nresid = 0
      real(kind=R8), parameter :: pd_tol = 1.0e-8_R8
C  per-thread PARDISO phase timings [s] (read and reset by b2uxus for
C  the B2PROF profiler): 1 csr, 2 analysis, 3 factor, 4 solve,
C  5 release
      real(kind=R8), save :: pd_t(5) = 0.0_R8   !! timer
#ifdef _OPENMP
!$omp threadprivate(pd_t)
#endif
      contains 

      subroutine SolvePARDISO(nCv, nz, b, sol, name, flag)
      implicit none

      !--------------------------------------
      ! TODO. At list of optional todos:
      ! 1. The initialization phase can be moved to a separate routine and the parameters can be saved in the module.
      ! 2. The solver settings can perhaps be further optimized for B2.5 matrices.
      ! 3. The shape of the stencils for each equation remains unchanged throughout the equations. It might be possible to save and store some
      !    pre-computed info per equation to prevent re-computing it at every equation.
      !--------------------------------------
      ! Arguments
      integer, intent(in) :: nCv, nz
      character*(*) :: name
      real(kind=R8), intent(in) :: b(nCv)       !! right-hand side
      real(kind=R8), intent(out) :: sol(nCv)    !! solution
      integer, intent(out) :: flag

#ifdef PARDISO
      !--------------------------------------
      ! Internal MKL PARDISO variables
      integer :: ia_t(nz), ja_t(nz)        !! ia_t, ja_t, a_t = matrix in triplet format
      real(kind=R8) :: a_t(nz)
      integer(kind=I8) :: pt(64)  ! internal solver memory pointer
      integer :: iparm(64)
      integer :: maxfct, mnum, mtype, phase, nrhs
      integer :: error
      integer :: ia(nCv+1), ja(nz)         !! ia, ja, a = matrix in CSR format, needed by PARDISO
      real(kind=R8) :: a(nz)
      real(kind=R8) :: tpd, tpd1   !! timer

      !--------------------------------------
      ! Read in matrix from b2mod_ma28 (storage can perhaps be moved in the future)
      tpd = pd_wtime()   !! timer
      ia_t = irnh(1:nz)
      ja_t = icnh(1:nz)
      a_t = a1h(1:nz)

      !--------------------------------------
      ! Convert triplet to CSR format
      call TripletToCSR(nCv, nz, ia_t, ja_t, a_t, ia, ja, a)
      tpd1 = pd_wtime()   !! timer
      pd_t(1) = pd_t(1) + (tpd1-tpd)   !! timer
      tpd = tpd1   !! timer

      !--------------------------------------
      ! Initialization
      pt = 0_I8
      iparm = 0
      maxfct = 1
      mnum = 1
      mtype = 11       ! Real unsymmetric
      phase = 0
      nrhs = 1
      error = 0

      !--------------------------------------
      ! Initialize default iparm
      iparm(1) = 1       ! use default parameters
      iparm(2) = 2       ! Fill-in reordering from METIS (optional)
      iparm(3) = 0
      iparm(4) = 0
      iparm(5) = 0
      iparm(6) = 0
      iparm(7) = 0
      iparm(8) = 0
      iparm(9) = 13      ! perturb the pivot elements
      iparm(10) = 1      ! scaling
      iparm(11) = 0
      iparm(12) = 0
      iparm(13) = 0
      iparm(14) = 0
      iparm(15) = 0
      iparm(16) = 0
      iparm(17) = -1     ! output: number of nonzeros in factor
      iparm(18) = -1     ! output: Mflops
      iparm(19) = 0
      iparm(20) = 0

      !--------------------------------------
      ! Override some default settings to match ma28 almost exactly
      iparm(10) = 13   ! pivoting strategy
      iparm(11) = 1    ! scaling
      iparm(13) = 1    ! matching-based ordering

      !--------------------------------------
      ! Reuse of the analysis for this matrix name (see pd_reuse_solve)
      if (pd_mode .lt. 0) call pd_init_mode()
      if (pd_mode .eq. 1) then
        call pd_reuse_solve(nCv, nz, ia, ja, a, b, sol, name, iparm,
     .                      tpd, flag)
        if (flag .ne. -999) return
      endif

      !--------------------------------------
      ! Step 1: Analysis
      phase = 11
      call pardiso(pt, maxfct, mnum, mtype, phase, nCv, a, ia, ja, 
     .          0, nrhs, iparm, 0, b, sol, error)
      tpd1 = pd_wtime()   !! timer
      pd_t(2) = pd_t(2) + (tpd1-tpd)   !! timer
      tpd = tpd1   !! timer

      if (error /= 0) then
        print *, 'SolvePARDISO: Analysis failed with error =', error
        print *, 'Called from ',trim(name)
        flag = error
        return
      endif

      !--------------------------------------
      ! Step 2: Numerical factorization
      phase = 22
      call pardiso(pt, maxfct, mnum, mtype, phase, nCv, a, ia, ja, 
     .          0, nrhs, iparm, 0, b, sol, error)
      tpd1 = pd_wtime()   !! timer
      pd_t(3) = pd_t(3) + (tpd1-tpd)   !! timer
      tpd = tpd1   !! timer

      if (error /= 0) then
        print *, 'SolvePARDISO: Factorization failed with error =',error
        print *, 'Called from ',trim(name)
        flag = error
        return
      endif

      !--------------------------------------
      ! Step 3: Solve
      phase = 33
      call pardiso(pt, maxfct, mnum, mtype, phase, nCv, a, ia, ja, 
     .          0, nrhs, iparm, 0, b, sol, error)
      tpd1 = pd_wtime()   !! timer
      pd_t(4) = pd_t(4) + (tpd1-tpd)   !! timer
      tpd = tpd1   !! timer

      if (error /= 0) then
        print *, 'SolvePARDISO: Solve failed with error =', error
        print *, 'Called from ',trim(name)
        flag = error
        return
      endif

      flag = 0

      !--------------------------------------
      ! Step 4: Release internal memory
      phase = -1
      call pardiso(pt, maxfct, mnum, mtype, phase, nCv, a, ia, ja, 
     .          0, nrhs, iparm, 0, b, sol, error)
      tpd1 = pd_wtime()   !! timer
      pd_t(5) = pd_t(5) + (tpd1-tpd)   !! timer
      tpd = tpd1   !! timer
#else
      flag = -1
      sol = 0.0_R8
      call xerrab('PARDISO not available! Link and re-compile with'//
     . ' PARDISO library')
#endif
      return
      end subroutine SolvePARDISO


      subroutine pd_set_options(ireuse, ireanal)
!!!   set from the switches b2uxus_pardiso_reuse / b2uxus_pardiso_reanal
!!!   (b2mod_switches); must be called before the first PARDISO solve
      integer, intent(in) :: ireuse, ireanal
      pd_opt_reuse = ireuse
      pd_opt_reanal = ireanal
      end subroutine pd_set_options


      subroutine TripletToCSR(n, nz, irn, jcn, a_triplet, ia, ja,
     .                         a_csr)
      implicit none
      integer, intent(in) :: n       ! Number of rows
      integer, intent(in) :: nz      ! Number of nonzeros
      integer, intent(in) :: irn(nz) ! Row indices (1-based)
      integer, intent(in) :: jcn(nz) ! Column indices (1-based)
      real(kind=R8), intent(in) :: a_triplet(nz) ! Values

      integer, intent(out) :: ia(n+1) ! Row pointers (CSR)
      integer, intent(out) :: ja(nz)  ! Column indices (CSR)
      real(kind=R8), intent(out) :: a_csr(nz) ! Values in CSR

      ! Local variables
      integer :: i, row
      integer, allocatable :: row_counts(:)
      integer :: ptr

      !-----------------------------------
      ! Step 1: count number of nonzeros per row
      allocate(row_counts(n))
      row_counts = 0

      do i = 1, nz
        row = irn(i)
        row_counts(row) = row_counts(row) + 1
      end do

      !-----------------------------------
      ! Step 2: build row pointer array
      ia(1) = 1
      do i = 1, n
        ia(i+1) = ia(i) + row_counts(i)
      end do

      !-----------------------------------
      ! Step 3: temporary position array to track fill
      row_counts = 0

      !-----------------------------------
      ! Step 4: fill ja and a_csr arrays
      do i = 1, nz
       row = irn(i)
       ptr = ia(row) + row_counts(row)
       ja(ptr) = jcn(i)
       a_csr(ptr) = a_triplet(i)
       row_counts(row) = row_counts(row) + 1
      end do

      !-----------------------------------
      deallocate(row_counts)

      return
      end subroutine TripletToCSR


#ifdef PARDISO
      subroutine pd_init_mode()
!$omp critical (pd_cache_lock)
      if (pd_mode .lt. 0) then
        pd_reanal_every = max(0, pd_opt_reanal)
        if (pd_opt_reuse.eq.0) then
          pd_mode = 0
          write(*,*) 'SolvePARDISO: analysis reuse switched off'
        else
          pd_mode = 1
          write(*,*) 'SolvePARDISO: reusing the analysis per matrix',
     .               ' name; re-analysis every', pd_reanal_every,
     .               ' uses (0 = only when needed)'
        endif
      endif
!$omp end critical (pd_cache_lock)
      end subroutine pd_init_mode

!!! Analysis (phase 11) for cache entry k, releasing an older handle.
      subroutine pd_analyse(k, n, nz, ia, ja, a, b, sol, iparm0, error,
     .                      tpd)
      integer, intent(in) :: k, n, nz, ia(n+1), ja(nz), iparm0(64)
      real(kind=R8), intent(in) :: a(nz), b(n)
      real(kind=R8), intent(inout) :: sol(n), tpd
      integer, intent(out) :: error
      integer :: phase
      integer, parameter :: maxfct=1, mnum=1, mtype=11, nrhs=1
      real(kind=R8) :: tpd1   !! timer
      logical :: first
      first = pd_cache(k)%n .eq. 0
      if (.not.first) then
        phase = -1
        call pardiso(pd_cache(k)%pt, maxfct, mnum, mtype, phase,
     .    pd_cache(k)%n, a, ia, ja, 0, nrhs, pd_cache(k)%iparm, 0,
     .    b, sol, error)
        tpd1 = pd_wtime()   !! timer
        pd_t(5) = pd_t(5) + (tpd1-tpd)   !! timer
        tpd = tpd1   !! timer
      endif
      pd_cache(k)%pt = 0_I8
      pd_cache(k)%iparm = iparm0
      pd_cache(k)%n = 0
      phase = 11
      call pardiso(pd_cache(k)%pt, maxfct, mnum, mtype, phase, n, a,
     .  ia, ja, 0, nrhs, pd_cache(k)%iparm, 0, b, sol, error)
      tpd1 = pd_wtime()   !! timer
      pd_t(2) = pd_t(2) + (tpd1-tpd)   !! timer
      tpd = tpd1   !! timer
      if (error .ne. 0) return
      if (allocated(pd_cache(k)%ia)) then
        if (size(pd_cache(k)%ia).ne.n+1) deallocate(pd_cache(k)%ia)
      endif
      if (allocated(pd_cache(k)%ja)) then
        if (size(pd_cache(k)%ja).ne.nz) deallocate(pd_cache(k)%ja)
      endif
      if (.not.allocated(pd_cache(k)%ia)) allocate(pd_cache(k)%ia(n+1))
      if (.not.allocated(pd_cache(k)%ja)) allocate(pd_cache(k)%ja(nz))
      pd_cache(k)%ia = ia
      pd_cache(k)%ja = ja
      pd_cache(k)%n = n
      pd_cache(k)%nz = nz
      pd_cache(k)%nuse = 0
      pd_cache(k)%reanal = .false.
!$omp atomic
      pd_nanal = pd_nanal + 1
      if (first.and.b2prof_state.gt.0)
     .  write(*,'(a,a,a,i10)') ' SolvePARDISO: new cached ',
     .  'analysis for ', trim(pd_cache(k)%key)//', nnz(LU) =',
     .  pd_cache(k)%iparm(18)
      end subroutine pd_analyse

!!! Factorise and solve with the cached analysis for this matrix name.
!!! flag = -999: no cache entry available, caller uses the original path.
      subroutine pd_reuse_solve(n, nz, ia, ja, a, b, sol, name, iparm0,
     .                          tpd, flag)
      integer, intent(in) :: n, nz, ia(n+1), ja(nz), iparm0(64)
      real(kind=R8), intent(in) :: a(nz), b(n)
      real(kind=R8), intent(out) :: sol(n)
      character*(*), intent(in) :: name
      real(kind=R8), intent(inout) :: tpd   !! timer
      integer, intent(out) :: flag
      integer :: k, i, j, phase, error, itry, nres
      integer, parameter :: maxfct=1, mnum=1, mtype=11, nrhs=1
      logical :: newpat, fresh
      real(kind=R8) :: tpd1, rmax, bmax, s
      character(len=64) :: key
      key = name
      k = 0
!$omp critical (pd_cache_lock)
      do i = 1, pd_ncache
        if (pd_cache(i)%key .eq. key) then
          k = i
          exit
        endif
      enddo
      if (k.eq.0 .and. pd_ncache.lt.npd_max) then
        pd_ncache = pd_ncache + 1
        k = pd_ncache
        pd_cache(k)%key = key
        pd_cache(k)%n = 0
        pd_cache(k)%reanal = .true.
      endif
!$omp end critical (pd_cache_lock)
      if (k .eq. 0) then
        flag = -999
        return
      endif
      sol = 0.0_R8
      newpat = pd_cache(k)%n.ne.n .or. pd_cache(k)%nz.ne.nz
      if (.not.newpat) then
        do i = 1, n+1
          if (pd_cache(k)%ia(i).ne.ia(i)) then
            newpat = .true.
            exit
          endif
        enddo
      endif
      if (.not.newpat) then
        do i = 1, nz
          if (pd_cache(k)%ja(i).ne.ja(i)) then
            newpat = .true.
            exit
          endif
        enddo
      endif
      if (pd_reanal_every.gt.0) then
        if (pd_cache(k)%nuse.ge.pd_reanal_every)
     .    pd_cache(k)%reanal = .true.
      endif
      do itry = 1, 2
        fresh = .false.
        if (newpat .or. pd_cache(k)%reanal) then
          call pd_analyse(k, n, nz, ia, ja, a, b, sol, iparm0, error,
     .                    tpd)
          if (error .ne. 0) then
            print *, 'SolvePARDISO: Analysis failed with error =',
     .               error
            print *, 'Called from ',trim(name)
            flag = error
            return
          endif
          newpat = .false.
          fresh = .true.
        endif
        phase = 22
        call pardiso(pd_cache(k)%pt, maxfct, mnum, mtype, phase, n,
     .    a, ia, ja, 0, nrhs, pd_cache(k)%iparm, 0, b, sol, error)
        tpd1 = pd_wtime()   !! timer
        pd_t(3) = pd_t(3) + (tpd1-tpd)   !! timer
        tpd = tpd1   !! timer
        if (error .ne. 0) then
          if (.not.fresh) then
            pd_cache(k)%reanal = .true.
            cycle
          endif
          print *, 'SolvePARDISO: Factorization failed with error =',
     .             error
          print *, 'Called from ',trim(name)
          flag = error
          return
        endif
C  perturbed pivots: analyse again at the next call for this matrix
        if (pd_cache(k)%iparm(14) .gt. 0) pd_cache(k)%reanal = .true.
        phase = 33
        call pardiso(pd_cache(k)%pt, maxfct, mnum, mtype, phase, n,
     .    a, ia, ja, 0, nrhs, pd_cache(k)%iparm, 0, b, sol, error)
        tpd1 = pd_wtime()   !! timer
        pd_t(4) = pd_t(4) + (tpd1-tpd)   !! timer
        tpd = tpd1   !! timer
        if (error .ne. 0) then
          if (.not.fresh) then
            pd_cache(k)%reanal = .true.
            cycle
          endif
          print *, 'SolvePARDISO: Solve failed with error =', error
          print *, 'Called from ',trim(name)
          flag = error
          return
        endif
        if (fresh) exit
C  residual check of the solution obtained with a reused analysis
        rmax = 0.0_R8
        bmax = 0.0_R8
        do i = 1, n
          s = b(i)
          do j = ia(i), ia(i+1)-1
            s = s - a(j)*sol(ja(j))
          enddo
          rmax = max(rmax, abs(s))
          bmax = max(bmax, abs(b(i)))
        enddo
        tpd1 = pd_wtime()   !! timer
        pd_t(4) = pd_t(4) + (tpd1-tpd)   !! timer
        tpd = tpd1   !! timer
        if (rmax .le. pd_tol*max(bmax, tiny(1.0_R8))) exit
        pd_cache(k)%reanal = .true.
!$omp atomic capture
        pd_nresid = pd_nresid + 1
        nres = pd_nresid
!$omp end atomic
        if (nres.eq.1 .or. nres.eq.10 .or. nres.eq.100 .or.
     .      mod(nres,1000).eq.0) write(*,'(a,i9,a,a)')
     .    ' SolvePARDISO: residual check failed', nres,
     .    ' times in total; re-analysed ', trim(name)
      enddo
      pd_cache(k)%nuse = pd_cache(k)%nuse + 1
      flag = 0
      end subroutine pd_reuse_solve
#endif

!!    wall-clock time for the PARDISO phase timers
      real(kind=R8) function pd_wtime()
#ifdef _OPENMP
      real(kind=R8), external :: omp_get_wtime
      pd_wtime = omp_get_wtime()
#else
      integer(kind=I8) :: ic, ir
      call system_clock(ic, ir)
      pd_wtime = real(ic,R8)/real(max(ir,1_I8),R8)
#endif
      end function pd_wtime

      end module b2mod_pardiso
