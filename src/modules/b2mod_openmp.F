      module b2mod_openmp
      use b2mod_types
#if !defined CRAY
!$      use omp_lib       ! IGNORE
#endif
      implicit none
C  B2PROF profiler state (see b2prof_* below)
      integer, parameter :: nb2prof = 60, nb2loop = 16
      integer, parameter :: mxb2sp = 199, mxb2th = 255
      integer, save :: b2prof_state = -1, b2prof_every = 0
      integer, save :: b2prof_ncall = 0
      integer, save :: b2prof_n(nb2prof) = 0
      real(kind=R8), save :: b2prof_last = 0.0_R8
      logical, save :: b2prof_skip = .false.
      real(kind=R8), save :: b2prof_t(nb2prof) = 0.0_R8
      real(kind=R8), save :: b2prof_spt(0:mxb2sp,nb2loop) = 0.0_R8
      real(kind=R8), save :: b2prof_tht(0:mxb2th,nb2loop) = 0.0_R8
      character*14, save :: b2prof_name(nb2prof) = ' '
      character*12, parameter :: b2prof_lname(nb2loop) = (/
     &  'cont        ', 'xppb_tfnb_1 ', 'xppb_tfnb_2 ', 'momentum    ',
     &  'mo_frict    ', 'mo_gp_visc  ', 'mo_siav     ', 'mo_src      ',
     &  'mo_solve    ', 'us_storage  ', 'anal ad/pd  ', 'fact bd/pd  ',
     &  'solve id/pd ', 'pd_release  ', 'pd_csr      ', 'spare16     '/)

      contains

      logical function in_parallel()
      in_parallel = .false.
!$      in_parallel = OMP_IN_PARALLEL()
      end function in_parallel

      integer function get_num_threads()
#ifdef _OPENMP
      if(OMP_IN_PARALLEL()) then
!$      get_num_threads = omp_get_num_threads()
      else
!$      get_num_threads = omp_get_max_threads()
      end if
#else
      get_num_threads = 1
#endif
      end function get_num_threads

      integer function get_thread_num()
      get_thread_num = 0
!$    get_thread_num = omp_get_thread_num()
      end function get_thread_num

#if !defined GFORTRAN && !defined NAGFOR && !defined PGF90
#if !defined CRAY
      function get_stacksize_s()
      integer(kind=I8) :: get_stacksize_s
      get_stacksize_s = 0
!$    get_stacksize_s = kmp_get_stacksize_s()
#else
      function get_stacksize_s()
      character*12 get_stacksize_s
      character*12 stacksize
      logical streql
      external streql
      call getenv ('KMP_STACKSIZE', stacksize)
      if (streql(stacksize,' '))
     & call getenv ('OMP_STACKSIZE', stacksize)
      if (streql(stacksize,' ')) stacksize = '128 MB'
      get_stacksize_s = trim(stacksize)
#endif
      end function get_stacksize_s
#elif defined GFORTRAN
      function get_stacksize_s()
      character*12 get_stacksize_s
      character*12 stacksize
      logical streql
      external streql
      call getenv ('OMP_STACKSIZE', stacksize)
      if (streql(stacksize,' ')) stacksize = '128 MB'
      get_stacksize_s = trim(stacksize)
      end function get_stacksize_s
#endif

      subroutine print_openmp_info()
#ifdef _OPENMP
      if (get_num_threads().gt.1) then
        write(*,'(A,I3,A)') 'B2.5 running in OpenMP mode using ',
     &   get_num_threads(),' threads.'
      else
        write(*,'(A,I3,A)') 'B2.5 running in OpenMP mode using ',
     &   get_num_threads(),' thread.'
      end if
#if !defined NAGFOR && !defined PGF90
      if (get_num_threads().gt.1)
     & write(*,*) ' Stack size allotted per thread is : ',
     & get_stacksize_s()
#endif
#else
      write(*,*) 'B2.5 running in serial mode, without ',
     & 'OpenMP threads.'
#endif
      end subroutine print_openmp_info


!!! ------------------------------------------------------------------
!!! Lightweight wall-clock profiler (B2PROF).
!!! b2prof_lap(k): time since the previous lap goes to region k.
!!!   Call only outside parallel regions (master/serial code).
!!! b2prof_sp(il, is, t0): inside a parallel species loop, adds the time
!!!   since t0 (b2prof_now()) to species is of loop il and to the
!!!   calling thread. Different iterations write different elements.
!!! b2prof_report(): prints the table every N calls of b2mndt, with N
!!!   the b2mn.dat input parameter b2mndr_profile (default 0 = off).
      real(kind=R8) function b2prof_now()
      integer(kind=I8) :: ic, ir
#ifdef _OPENMP
!$    b2prof_now = omp_get_wtime()
#else
      call system_clock(ic, ir)
      b2prof_now = real(ic,R8)/real(max(ir,1_I8),R8)
#endif
      end function b2prof_now

      subroutine b2prof_init()
!!!   profiling is off unless switched on by b2prof_setup
      if (b2prof_state .ge. 0) return
      b2prof_state = 0
      end subroutine b2prof_init

      subroutine b2prof_setup(nevery)
!!!   switch the B2.5 profiler on (nevery > 0: report after every
!!!   nevery b2mndt calls) or off (nevery <= 0). Called once from the
!!!   driver with the input parameter b2mndr_profile.
      integer, intent(in) :: nevery
      b2prof_ncall = 0
      b2prof_n = 0
      b2prof_t = 0.0_R8
      b2prof_spt = 0.0_R8
      b2prof_tht = 0.0_R8
      if (nevery .gt. 0) then
        b2prof_state = 1
        b2prof_every = nevery
        write(*,*) 'B2PROF: timing report after every', nevery,
     &             ' b2mndt calls'
      else
        b2prof_state = 0
      end if
      b2prof_last = b2prof_now()
!!!   the first lap after setup would contain the remaining driver
!!!   initialisation: start timing at that lap instead
      b2prof_skip = .true.
      end subroutine b2prof_setup

      subroutine b2prof_lap(k, name)
      integer, intent(in) :: k
      character*(*), intent(in) :: name
      real(kind=R8) :: t
      if (b2prof_state .lt. 0) call b2prof_init()
      if (b2prof_state .eq. 0) return
      if (k.lt.1 .or. k.gt.nb2prof) return
      t = b2prof_now()
      if (b2prof_skip) then
        b2prof_skip = .false.
        b2prof_last = t
        return
      end if
      b2prof_t(k) = b2prof_t(k) + (t - b2prof_last)
      b2prof_n(k) = b2prof_n(k) + 1
      if (b2prof_name(k)(1:1).eq.' ') b2prof_name(k) = name
      b2prof_last = t
      end subroutine b2prof_lap

      subroutine b2prof_sp(il, is, t0)
      integer, intent(in) :: il, is
      real(kind=R8), intent(in) :: t0
      real(kind=R8) :: dt
      integer :: it
      if (b2prof_state .le. 0) return
      if (il.lt.1 .or. il.gt.nb2loop) return
      if (is.lt.0 .or. is.gt.mxb2sp) return
      dt = b2prof_now() - t0
      it = 0
!$    it = omp_get_thread_num()
      b2prof_spt(is,il) = b2prof_spt(is,il) + dt
      if (it.le.mxb2th) b2prof_tht(it,il) = b2prof_tht(it,il) + dt
      end subroutine b2prof_sp

      subroutine b2prof_thl(il, t)
!!!   per-thread section timer: adds the time since t to section il of
!!!   the calling thread and resets t (t must be private to the thread)
      integer, intent(in) :: il
      real(kind=R8), intent(inout) :: t
      real(kind=R8) :: tn
      integer :: it
      if (b2prof_state .le. 0) return
      if (il.lt.1 .or. il.gt.nb2loop) return
      tn = b2prof_now()
      it = 0
!$    it = omp_get_thread_num()
      if (it.le.mxb2th) b2prof_tht(it,il) = b2prof_tht(it,il) + (tn-t)
      t = tn
      end subroutine b2prof_thl

      subroutine b2prof_thadd(il, dt)
!!!   adds dt to section il of the calling thread
      integer, intent(in) :: il
      real(kind=R8), intent(in) :: dt
      integer :: it
      if (b2prof_state .le. 0) return
      if (il.lt.1 .or. il.gt.nb2loop) return
      it = 0
!$    it = omp_get_thread_num()
      if (it.le.mxb2th) b2prof_tht(it,il) = b2prof_tht(it,il) + dt
      end subroutine b2prof_thadd

      subroutine b2prof_count()
      if (b2prof_state .lt. 0) call b2prof_init()
      if (b2prof_state .eq. 0) return
      b2prof_ncall = b2prof_ncall + 1
      if (mod(b2prof_ncall, b2prof_every) .eq. 0) call b2prof_report()
      end subroutine b2prof_count

      subroutine b2prof_report()
      integer :: k, il, is, it, nsp, nth
      real(kind=R8) :: tot, s, smax
      if (b2prof_state .le. 0) return
      tot = sum(b2prof_t)
      write(*,'(a,i8,a,i4,a,f12.3,a)') ' B2PROF after ', b2prof_ncall,
     &  ' b2mndt calls, threads=', get_num_threads(),
     &  ', total ', tot, ' s'
      do k = 1, nb2prof
        if (b2prof_n(k).eq.0) cycle
        write(*,'(a,i3,1x,a14,f12.3,a,f6.1,a,f10.3,a)') ' B2PROF ',
     &   k, b2prof_name(k), b2prof_t(k), ' s ',
     &   100.0_R8*b2prof_t(k)/max(tot,1.0e-30_R8), ' %',
     &   1000.0_R8*b2prof_t(k)/real(max(b2prof_ncall,1),R8),
     &   ' ms/call'
      end do
      do il = 1, nb2loop
        s = sum(b2prof_tht(:,il))
        if (s .le. 0.0_R8) cycle
        nsp = 0
        do is = 0, mxb2sp
          if (b2prof_spt(is,il).gt.0.0_R8) nsp = is+1
        end do
        nth = 0
        smax = 0.0_R8
        do it = 0, mxb2th
          if (b2prof_tht(it,il).gt.0.0_R8) nth = it+1
          smax = max(smax, b2prof_tht(it,il))
        end do
        write(*,'(a,i2,1x,a12,a,f10.3,a,f10.3,a)') ' B2PROF loop',
     &   il, b2prof_lname(il), ' busy sum', s, ' s  slowest thread',
     &   smax, ' s'
        if (nsp.gt.0) write(*,'(a,i2,a,*(1x,f8.3))') ' B2PROF loop',
     &   il, ' per species [s]:', (b2prof_spt(is,il), is=0,nsp-1)
        write(*,'(a,i2,a,*(1x,f8.3))') ' B2PROF loop', il,
     &   ' per thread  [s]:', (b2prof_tht(it,il), it=0,nth-1)
      end do
      end subroutine b2prof_report

      end module b2mod_openmp
