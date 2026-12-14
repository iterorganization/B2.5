      subroutine xertst (lcond, messg)
      use b2mod_types
      implicit none
      logical lcond
      character messg*(*)
*     ------------------------------------------------------------------
*     XERTST tests a condition; if violated, calls xerrab to terminate
*     execution.
*     ------------------------------------------------------------------
      external xerrab
*     ------------------------------------------------------------------
      if (.not.lcond) then
       call xerrab (messg)
      endif
      return
*     ------------------------------------------------------------------
      end subroutine xertst

      subroutine b25_mpi_stop
#if ( defined(USE_MPI) && MPI_MOD > 0 )
      use mpi     ! IGNORE
#endif
      implicit none
#ifdef USE_MPI
#if MPI_MOD < 1
      include 'mpif.h'
#endif
      integer ierr_mpi
      logical init_mpi
#ifdef B25_EIRENE
      logical ltrigger

      ltrigger=.false.
#endif
      call mpi_initialized(init_mpi,ierr_mpi)
      if (init_mpi) then
#ifdef USE_OPENMP_MPI_ALT
        call b25_alt_barrier
#endif
#ifdef B25_EIRENE
        call mpi_bcast(ltrigger,1,MPI_LOGICAL,0,
     .                   MPI_COMM_WORLD,ierr_mpi)
#endif
        call mpi_barrier(MPI_COMM_WORLD,ierr_mpi)
        call mpi_finalize(ierr_mpi)
      end if
#endif
      return
      end subroutine b25_mpi_stop

#ifdef USE_OPENMP_MPI_ALT
      subroutine b25_alt_barrier
*     ------------------------------------------------------------------
*     B25_ALT_BARRIER is called by all MPI ranks before the broadcast
*     of the Eirene trigger, in builds where B2.5 runs on the OpenMP
*     threads of rank 0 and Eirene on all ranks, on the same CPUs. The
*     other ranks wait in it for rank 0 sleeping, not polling inside a
*     blocking MPI call, so that the B2.5 threads get the CPUs.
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
#error "USE_OPENMP_MPI_ALT needs MPI 3 or later (MPI_IBARRIER)"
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
      end subroutine b25_alt_barrier
#endif
