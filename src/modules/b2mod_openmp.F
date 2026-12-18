      module b2mod_openmp
      use b2mod_types
#if !defined CRAY
!$      use omp_lib       ! IGNORE
#endif
      implicit none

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

#if ( defined(USE_MPI) && defined(_OPENMP) && defined(B25_EIRENE) )
      subroutine b25_sleep_barrier
*     ------------------------------------------------------------------
*     B25_SLEEP_BARRIER is called by all MPI ranks before the broadcast
*     of the Eirene trigger, in builds with OpenMP and MPI, where B2.5
*     runs on the OpenMP threads of rank 0 and Eirene on all ranks, in
*     turn on the same CPUs. The other ranks wait in it for rank 0 sleeping, not
*     polling inside a blocking MPI call, so that the B2.5 threads get
*     the CPUs.
*     ------------------------------------------------------------------
#if MPI_MOD > 0
      use mpi     ! IGNORE
#endif
      use, intrinsic :: iso_c_binding, only : c_int
      implicit none
#if MPI_MOD < 1
      include 'mpif.h'
#endif
#if MPI_VERSION < 3
#error "OpenMP with MPI needs MPI 3 or later (MPI_IBARRIER)"
#endif
      interface
        function usleep (usec) bind(c, name='usleep')
          import :: c_int
          integer (kind=c_int), value :: usec
          integer (kind=c_int) :: usleep
        end function usleep
      end interface
      integer request_mpi, ierr_mpi
      integer (kind=c_int) :: irc
      logical done

      call mpi_ibarrier(MPI_COMM_WORLD,request_mpi,ierr_mpi)
      done=.false.
      do while (.not.done)
        call mpi_test(request_mpi,done,MPI_STATUS_IGNORE,ierr_mpi)
        if (.not.done) irc=usleep(1000_c_int)
      enddo
      return
      end subroutine b25_sleep_barrier
#endif

#if ( defined(_OPENMP) && defined(B25_EIRENE) )
      subroutine b25_eirene_threads (start)
*     ------------------------------------------------------------------
*     B25_EIRENE_THREADS is called before (start=.true.) and after
*     (start=.false.) each Eirene call. It switches the number of OpenMP
*     threads between that of B2.5 (OMP_NUM_THREADS) and that of each
*     Eirene process (EIRENE_NUM_THREADS). If the latter is not set, it
*     is 1 with MPI, and the same as for B2.5 without MPI.
*     ------------------------------------------------------------------
      use omp_lib ! IGNORE
      implicit none
      logical, intent(in) :: start
      integer, save :: nthr_b25=0, nthr_eir=0
      integer :: ios
      character(len=16) :: val

      if (nthr_b25.eq.0) then
        nthr_b25=omp_get_max_threads()
        call get_environment_variable('EIRENE_NUM_THREADS',val,
     .                                status=ios)
        if (ios.eq.0) read(val,*,iostat=ios) nthr_eir
        if (ios.ne.0 .or. nthr_eir.lt.1) then
#ifdef USE_MPI
          nthr_eir=1
#else
          nthr_eir=nthr_b25
#endif
        endif
      endif
      if (start) then
        call omp_set_num_threads(nthr_eir)
      else
        call omp_set_num_threads(nthr_b25)
      endif
      return
      end subroutine b25_eirene_threads
#endif

      end module b2mod_openmp
