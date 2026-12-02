c
C RHW 18.08.92: UEBERARBEITETE VERSION VON RFS UEBERNOMMEN.
C
*//B2YT_NGREAD//
*=======================================================================
*                 S U B R O U T I N E  B 2 Y T _ N G R E A D
*=======================================================================
*
*
*  1. PURPOSE
*
*     B2YT_NGREAD READS IN AND CONVERTS THE ATOM AND MOLECULE DATA OF
*     EIRENE FOR PLOT.
*
*
*=======================================================================
*//DECLARATIONS//

      subroutine b2yt_ngread
#ifdef B25_EIRENE
     .(solps_version, eirene_format, nx, ny, ns,
     . nx1, ny1, natm1, iatm1, nmol1, imol1, nion1, iion1, npls1, ipls1,
     . nfla, no_sputtering, savestratum, non_commensurate,
     . e_bundle_contr, jsep1, region1,
     . leftcut1, rightcut1, bottomcut1, topcut1, bottomiy1,
     . hx, hy, qc, vol, hxx, hyy, qc1)
#else
     .(ns)
#endif
c
c  version : 06.11.97 22:11
c
      use b2mod_types
      use b2mod_diag
      use b2mod_indirect
      use b2mod_constants
      use b2mod_b2cmpa
      use b2mod_subsys
#ifdef B25_EIRENE
      use eirmod_parmmod
     *   , only : nion, natm, nmol, npls
#ifdef WG_TODO
     *   ,        ndx, ndy, nstra
#endif
      use eirmod_extrab25
      use eirmod_clogau
      use eirmod_cinit
#endif
      implicit none

#ifdef B25_EIRENE
*  -- INPUT ARGUMENTS --
      integer nx,ny,ns,nx1,ny1
      integer natm1,nmol1,nion1,npls1,nfla,non_commensurate
      integer iatm1(natm), imol1(nmol), iion1(nion), ipls1(npls)
      integer jsep1
      integer region1(-1:nx1,-1:ny1,0:2)
      integer leftcut1(nncutmax), rightcut1(nncutmax)
      integer bottomcut1(nncutmax), topcut1(nncutmax)
      integer bottomiy1(-1:nx1,-1:ny1)
      real (kind=R8) :: e_bundle_contr(npls1,nfla)
      real (kind=R8) ::
     *  hx(-1:nx,-1:ny), hy(-1:nx,-1:ny), qc(-1:nx,-1:ny),
     *  vol(-1:nx,-1:ny),
     *  hxx(-1:nx1,-1:ny1), hyy(-1:nx1,-1:ny1), qc1(-1:nx1,-1:ny1)
      character*4 solps_version
      character*8 eirene_format
      logical savestratum(0:nstraid), no_sputtering
#else
      integer ns
#endif

*  -- LOCAL SCALARS --
      integer is, nplsi
#ifdef B25_EIRENE
#ifdef WG_TODO
      INTEGER NNX, NNY, IX, IY, istra, istra1, nplsi_in
      integer i, j, k, ncl, ncl1, nclm, jvftnew, nstra1, nfla1, n2
      integer, allocatable :: idum(:)
      real (kind=R8) :: wrk0(-1:nx,-1:ny1), field(0:nx+1,0:ny+1)
      real (kind=R8), allocatable :: dab1(:,:,:), tab1(:,:,:)
      real (kind=R8), allocatable :: dmb1(:,:,:), tmb1(:,:,:)
      real (kind=R8), allocatable :: dib1(:,:,:), tib1(:,:,:)
      real (kind=R8), allocatable :: rfa1(:,:,:), pfa1(:,:,:)
      real (kind=R8), allocatable :: rfm1(:,:,:), pfm1(:,:,:)
      real (kind=R8), allocatable :: refa1(:,:,:), pefa1(:,:,:)
      real (kind=R8), allocatable :: refm1(:,:,:), pefm1(:,:,:)
      real (kind=R8), allocatable :: emiss1(:,:), emissmol1(:,:)
      real (kind=R8), allocatable :: srcml1(:,:,:), edissml1(:,:,:,:)
      real (kind=R8), allocatable :: wldna1(:,:,:), ewlda1(:,:,:)
      real (kind=R8), allocatable :: wldnm1(:,:,:), ewldm1(:,:,:)
      real (kind=R8), allocatable :: wldra1(:,:,:), wldrm1(:,:,:)
      real (kind=R8), allocatable :: wldpa1(:,:,:), wldpm1(:,:,:)
      real (kind=R8), allocatable :: wldpp1(:,:,:)
      real (kind=R8), allocatable :: wlabsrp1(:,:)
      real (kind=R8), allocatable :: wlpump1(:,:)
      real (kind=R8), allocatable :: eneutrad1(:,:,:)
      real (kind=R8), allocatable :: emolrad1(:,:,:)
      real (kind=R8), allocatable :: eionrad1(:,:,:)
      real (kind=R8), allocatable :: eplsrad1(:,:,:)
      real (kind=R8), allocatable :: wldna1res(:,:), wldnm1res(:,:)
      real (kind=R8), allocatable :: ewlda1res(:,:), ewldm1res(:,:)
      real (kind=R8), allocatable :: ewldea1res(:,:), ewldem1res(:,:)
      real (kind=R8), allocatable :: wldspta1res(:,:), wldsptm1res(:,:)
      real (kind=R8), allocatable :: wldspta1(:,:,:), wldsptm1(:,:,:)
      real (kind=R8), allocatable :: ewldmr1res(:,:)
      real (kind=R8), allocatable :: wlpump1res(:,:)
      real (kind=R8), allocatable ::
     *  pdena1int(:,:), pdenm1int(:,:), pdeni1int(:,:),
     *  pdena1int_b2(:,:), pdenm1int_b2(:,:), pdeni1int_b2(:,:),
     *  edena1int(:,:), edenm1int(:,:), edeni1int(:,:),
     *  edena1int_b2(:,:), edenm1int_b2(:,:), edeni1int_b2(:,:)
      real (kind=R8), allocatable :: wd_old(:), wd_new(:)
      character*16, allocatable :: textan1(:), textmn1(:), textin1(:)
      character*8, allocatable :: eirtxt1(:)
      character*3 stnum
#endif
      character*256 filename
#ifdef WG_TODO
      logical ex, extra_time
#endif

*  -- PROCEDURES --
#ifdef WG_TODO
      integer convert_eirdiag, conformal_convert, lines_for_format
      character*40 :: get_Eir_hash
      logical streql
      external streql, get_Eir_hash

      interface
        subroutine rdneutrs(kard,dummy,ldmf,extra_time)
        use b2mod_types
        use eirmod_parmmod
        integer, intent(in) :: kard, ldmf
        real(kind=R8) :: dummy(nlimps,*)
        logical, intent(in), optional :: extra_time
        end subroutine rdneutrs
      end interface
#endif

      EXTERNAL GFSUB2
      external ipgeti
#endif

*=======================================================================
*//COMPUTATION//
C
      call subini ('b2yt_ngread')

      nplsi = 0
      do is = 0, ns-1
        if (.not.is_neutral(is)) nplsi = nplsi + 1
      end do

#ifdef B25_EIRENE
C
* ----------------------------------------------------------------------
*  READ EIRENE SPECIES DENSITIES AND TEMPERATURES
* ----------------------------------------------------------------------
*

      rewind (44)
      filename=fort_lc//'44.2'
      open(unit=45,file=filename,status='unknown')
      write(*,*) 'Writing '//trim(filename)
C
#ifdef WG_TODO
      READ (44,'(I4,2X,I4,2X,I8)',END=99,ERR=99) nnx,nny,jvft44_in
      if((streql(solps_version,'5.0').or.streql(solps_version,'5.2'))
     &   .and.
     &   (streql(eirene_format,'old').or.streql(eirene_format,'new')))
     & then
        jvftnew = min(jvft44_in,961228)
      else if (streql(solps_version,'4.3')) then
        jvftnew = min(jvft44_in,20080706)
      else if (streql(solps_version,'5.1')) then
        jvftnew = min(jvft44_in,20130210)
      else
        jvftnew = max(jvft44_in,20261124)
      endif
      WRITE(45,'(I4,2X,I4,2X,I8,2X,a40)') nx1,ny1,jvftnew,get_Eir_hash()
      if(jvft44_in.lt.20240311) then
        READ (44,'(I4,2X,I4,2X,I4)',END=99,ERR=99) natmi,nmoli,nioni
        nplsi_in = nplsi
        write(*,'(3a,5i5)') ' Dimensions in ',fort_lc,'44 =   ',
     .   nnx,nny,natmi,nmoli,nioni
        write(*,'(a,i5,a)')
     .   ' Assuming ',nplsi,' plasma background ion species present'
        WRITE(45,'(I4,2X,I4,2X,i4)')               natm1,nmol1,nion1
      else
        READ (44,'(I4,2X,I4,2X,I4,2X,I4)',END=99,ERR=99)
     .   natmi,nmoli,nioni,nplsi_in
        WRITE(45,'(I4,2X,I4,2X,I4,2X,I4)')
     .   natm1,nmol1,nion1,npls1
        write(*,'(3a,6i5)') ' Dimensions in ',fort_lc,'44 =   ',
     .   nnx,nny,natmi,nmoli,nioni,nplsi_in
      endif
      write(*,'(3a,6i5)') ' Dimensions in ',fort_lc,'44.2 = ',
     . nx1,ny1,natm1,nmol1,nion1,npls1
      write(*,'(a,2i5)') ' Array inner dimensions = ', ndx , ndy
      call xertst(nplsi_in.le.npls,'NGREAD: NPLSI > NPLS')
      call xertst(natmi .le. natm, 'NGREAD: NATMI > NATM')
      call xertst(nmoli .le. nmol, 'NGREAD: NMOLI > NMOL')
      call xertst(nioni .le. nion, 'NGREAD: NIONI > NION')
      call xertst(nnx   .le. ndx , 'NGREAD:   NNX > NDX ')
      call xertst(nny   .le. ndy , 'NGREAD:   NNY > NDY ')
      call alloc_b2mod_diag(nx,ny,ns,nnreg(0),nstra,natmi)
      n2 = nx1*ny1
      filename=fort_lc//'1'
      call find_file(filename,ex)
      filename=fort_lc//'33'
      if (.not.ex) call find_file(filename,nlwrmsh)
c
* labels
* neutral atoms
C
      do 11 IS = 1, NATMI
        READ (44,'(A)',END=99,ERR=99) TEXTAN(IS-1)
   11 CONTINUE
      allocate(textan1(0:natm1-1))
      do is = 1, natmi
        if (iatm1(is).ne.0) TEXTAN1(iatm1(is)-1) = TEXTAN(is-1)
      end do
      do is = 1, natm1
        WRITE(45,'(A)') TEXTAN1(IS-1)
      end do
      deallocate(textan1)
C
* neutral molecules
C
      do 12 IS = 1, NMOLI
        READ (44,'(A)',END=99,ERR=99) TEXTMN(IS-1)
   12 CONTINUE
      if (nmol1.gt.0) then
        allocate(textmn1(0:nmol1-1))
        do is = 1, nmoli
          if (imol1(is).ne.0) TEXTMN1(imol1(is)-1) = TEXTMN(is-1)
        end do
        do is = 1, nmol1
          WRITE(45,'(A)') TEXTMN1(IS-1)
        end do
        deallocate(textmn1)
      end if
C
* test ions
C
      do 13 IS = 1, NIONI
        READ (44,'(A)',END=99,ERR=99) TEXTIN(IS-1)
   13 CONTINUE
      if (nion1.gt.0) then
        allocate(textin1(0:nion1-1))
        do is = 1, nioni
          if (iion1(is).ne.0) TEXTIN1(iion1(is)-1) = TEXTIN(is-1)
        end do
        do is = 1, nion1
          WRITE(45,'(A)') TEXTIN1(IS-1)
        end do
        deallocate(textin1)
      end if
C
* data
* neutral atoms
C
      do 14 IS = 1, NATMI
        call gfsub2(44,ndx,ndy,nnx,nny,dab2(:,:,is,1))
   14 CONTINUE
      allocate (dab1(0:nx1+1,0:ny1+1,natm1))
      do is = 1, natmi
        if (iatm1(is).ne.0) then
          field(0:nx+1,0:ny+1) = dab2(0:nx+1,0:ny+1,is,1)
          call b2xtvc(nx, ny, nx1, ny1,
     &        field, dab1(0,0,iatm1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
        end if
      end do
      call write_title(45,'dab2',n2*natm1)
      call eirene_neutr(45,nx1,ny1,natm1,dab1,nx1,ny1,natm1,1,1)
      deallocate (dab1)

      do 24 IS = 1, NATMI
        call gfsub2(44,ndx,ndy,nnx,nny,tab2(:,:,is,1))
   24 CONTINUE
      allocate (tab1(0:nx1+1,0:ny1+1,natm1))
      do is = 1, natmi
        if (iatm1(is).ne.0) then
          field(0:nx+1,0:ny+1) = tab2(0:nx+1,0:ny+1,is,1)
          if (streql(solps_version,'4.3')) then
            do iy = 0, ny+1
              do ix = 0, nx+1
                if (dab2(ix,iy,is,1).eq.0.0_R8) then
                  field(ix,iy) = field(ix,iy)*ev
                end if
              end do
            end do
          end if
          call b2xtvc(nx, ny, nx1, ny1,
     &        field, tab1(0,0,iatm1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
        end if
      end do
      call write_title(45,'tab2',n2*natm1)
      call eirene_neutr(45,nx1,ny1,natm1,tab1,nx1,ny1,natm1,1,1)
      deallocate (tab1)

* neutral molecules
C
      do 15 IS = 1, NMOLI
        call gfsub2(44,ndx,ndy,nnx,nny,dmb2(:,:,is,1))
   15 CONTINUE
      if (nmol1.gt.0) then
        allocate (dmb1(0:nx1+1,0:ny1+1,nmol1))
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            field(0:nx+1,0:ny+1) = dmb2(0:nx+1,0:ny+1,is,1)
            call b2xtvc(nx, ny, nx1, ny1,
     &        field, dmb1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
          end if
        end do
        call write_title(45,'dmb2',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,dmb1,nx1,ny1,nmol1,1,1)
        deallocate(dmb1)
      end if

      do 25 IS = 1, NMOLI
        call gfsub2(44,ndx,ndy,nnx,nny,tmb2(:,:,is,1))
   25 CONTINUE
      if (nmol1.gt.0) then
        allocate (tmb1(0:nx1+1,0:ny1+1,nmol1))
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            field(0:nx+1,0:ny+1) = tmb2(0:nx+1,0:ny+1,is,1)
            if (streql(solps_version,'4.3')) then
              do iy = 0, ny+1
                do ix = 0, nx+1
                  if (dmb2(ix,iy,is,1).eq.0.0_R8) then
                    field(ix,iy) = field(ix,iy)*ev
                  end if
                end do
              end do
            end if
            call b2xtvc(nx, ny, nx1, ny1,
     &        field, tmb1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
          end if
        end do
        call write_title(45,'tmb2',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,tmb1,nx1,ny1,nmol1,1,1)
        deallocate(tmb1)
      end if

* test ions
C
      do 16 IS = 1, NIONI
        call gfsub2(44,ndx,ndy,nnx,nny,dib2(:,:,is,1))
   16 CONTINUE
      if (nion1.gt.0) then
        allocate (dib1(0:nx1+1,0:ny1+1,nion1))
        do is = 1, nioni
          if (iion1(is).ne.0) then
            field(0:nx+1,0:ny+1) = dib2(0:nx+1,0:ny+1,is,1)
            call b2xtvc(nx, ny, nx1, ny1,
     &        field, dib1(0,0,iion1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
          end if
        end do
        call write_title(45,'dib2',n2*nion1)
        call eirene_neutr(45,nx1,ny1,nion1,dib1,nx1,ny1,nion1,1,1)
        deallocate(dib1)
      end if

      do 26 IS = 1, NIONI
        call gfsub2(44,ndx,ndy,nnx,nny,tib2(:,:,is,1))
   26 CONTINUE
      if (nion1.gt.0) then
        allocate (tib1(0:nx1+1,0:ny1+1,nion1))
        do is = 1, nioni
          if (iion1(is).ne.0) then
            field(0:nx+1,0:ny+1) = tib2(0:nx+1,0:ny+1,is,1)
            if (streql(solps_version,'4.3')) then
              do iy = 0, ny+1
                do ix = 0, nx+1
                  if (dib2(ix,iy,is,1).eq.0.0_R8) then
                    field(ix,iy) = field(ix,iy)*ev
                  end if
                end do
              end do
            end if
            call b2xtvc(nx, ny, nx1, ny1,
     &        field, tib1(0,0,iion1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
          end if
        end do
        call write_title(45,'tib2',n2*nion1)
        call eirene_neutr(45,nx1,ny1,nion1,tib1,nx1,ny1,nion1,1,1)
        deallocate(tib1)
      end if

* neutral atom radial particle flux
C
      do 114 IS = 1, NATMI
        call gfsub2(44,ndx,ndy,nnx,nny,rfluxa(:,:,is,1))
  114 CONTINUE
      allocate (rfa1(0:nx1+1,0:ny1+1,natm1))
      do is = 1, natmi
        if (iatm1(is).ne.0) then
          field(0:nx+1,0:ny+1) = rfluxa(0:nx+1,0:ny+1,is,1)
          call b2xtfy (nx, ny, nx1, ny1, field, rfa1(0,0,iatm1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hx, hxx, bottomiy1)
        end if
      end do
      call write_title(45,'rfluxa',n2*natm1)
      call eirene_neutr(45,nx1,ny1,natm1,rfa1,nx1,ny1,natm1,1,1)
      deallocate (rfa1)

* neutral molecules radial particle flux
C
      do 115 IS = 1, NMOLI
        call gfsub2(44,ndx,ndy,nnx,nny,rfluxm(:,:,is,1))
  115 CONTINUE
      if (nmol1.gt.0) then
        allocate (rfm1(0:nx1+1,0:ny1+1,nmol1))
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            field(0:nx+1,0:ny+1) = rfluxm(0:nx+1,0:ny+1,is,1)
            call b2xtfy (nx, ny, nx1, ny1, field, rfm1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hx, hxx, bottomiy1)
          end if
        end do
        call write_title(45,'rfluxm',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,rfm1,nx1,ny1,nmol1,1,1)
        deallocate (rfm1)
      end if

* neutral atom poloidal particle flux
C
      allocate (pfa1(0:nx1+1,0:ny1+1,natm1))
      do 214 IS = 1, NATMI
        call gfsub2(44,ndx,ndy,nnx,nny,pfluxa(:,:,is,1))
  214 CONTINUE
      do is = 1, natmi
        if (iatm1(is).ne.0) then
          field(0:nx+1,0:ny+1) = pfluxa(0:nx+1,0:ny+1,is,1)
          call b2xtfx (nx, ny, nx1, ny1, field, pfa1(0,0,iatm1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hy, qc, hyy, qc1)
        end if
      end do
      call write_title(45,'pfluxa',n2*natm1)
      call eirene_neutr(45,nx1,ny1,natm1,pfa1,nx1,ny1,natm1,1,1)
      deallocate (pfa1)

* neutral molecules poloidal particle flux
C
      do 215 IS = 1, NMOLI
        call gfsub2(44,ndx,ndy,nnx,nny,pfluxm(:,:,is,1))
  215 CONTINUE
      if (nmol1.gt.0) then
        allocate (pfm1(0:nx1+1,0:ny1+1,nmol1))
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            field(0:nx+1,0:ny+1) = pfluxm(0:nx+1,0:ny+1,is,1)
            call b2xtfx (nx, ny, nx1, ny1, field, pfm1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hy, qc, hyy, qc1)
          end if
        end do
        call write_title(45,'pfluxm',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,pfm1,nx1,ny1,nmol1,1,1)
        deallocate (pfm1)
      end if

* neutral atom radial energy flux
C
      do 314 IS = 1, NATMI
        call gfsub2(44,ndx,ndy,nnx,nny,refluxa(:,:,is,1))
  314 CONTINUE
      allocate (refa1(0:nx1+1,0:ny1+1,natm1))
      do is = 1, natmi
        if (iatm1(is).ne.0) then
          field(0:nx+1,0:ny+1) = refluxa(0:nx+1,0:ny+1,is,1)
          call b2xtfy (nx, ny, nx1, ny1, field, refa1(0,0,iatm1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hx, hxx, bottomiy1)
        end if
      end do
      call write_title(45,'refluxa',n2*natm1)
      call eirene_neutr(45,nx1,ny1,natm1,refa1,nx1,ny1,natm1,1,1)
      deallocate (refa1)

* neutral molecules radial energy flux
C
      do 415 IS = 1, NMOLI
        call gfsub2(44,ndx,ndy,nnx,nny,refluxm(:,:,is,1))
  415 CONTINUE
      if (nmol1.gt.0) then
        allocate (refm1(0:nx1+1,0:ny1+1,nmol1))
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            field(0:nx+1,0:ny+1) = refluxm(0:nx+1,0:ny+1,is,1)
            call b2xtfy (nx, ny, nx1, ny1, field, refm1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hx, hxx, bottomiy1)
          end if
        end do
        call write_title(45,'refluxm',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,refm1,nx1,ny1,nmol1,1,1)
        deallocate (refm1)
      end if

* neutral atom poloidal energy flux
C
      allocate (pefa1(0:nx1+1,0:ny1+1,natm1))
      do 514 IS = 1, NATMI
        call gfsub2(44,ndx,ndy,nnx,nny,pefluxa(:,:,is,1))
  514 CONTINUE
      do is = 1, natmi
        if (iatm1(is).ne.0) then
          field(0:nx+1,0:ny+1) = pefluxa(0:nx+1,0:ny+1,is,1)
          call b2xtfx (nx, ny, nx1, ny1, field, pefa1(0,0,iatm1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hy, qc, hyy, qc1)
        end if
      end do
      call write_title(45,'pefluxa',n2*natm1)
      call eirene_neutr(45,nx1,ny1,natm1,pefa1,nx1,ny1,natm1,1,1)
      deallocate (pefa1)

* neutral molecules poloidal energy flux
C
      do 515 IS = 1, NMOLI
        call gfsub2(44,ndx,ndy,nnx,nny,pefluxm(:,:,is,1))
  515 CONTINUE
      if (nmol1.gt.0) then
        allocate (pefm1(0:nx1+1,0:ny1+1,nmol1))
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            field(0:nx+1,0:ny+1) = pefluxm(0:nx+1,0:ny+1,is,1)
            call b2xtfx (nx, ny, nx1, ny1, field, pefm1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc, jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        hy, qc, hyy, qc1)
          end if
        end do
        call write_title(45,'pefluxm',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,pefm1,nx1,ny1,nmol1,1,1)
        deallocate (pefm1)
      end if

      call gfsub2(44,ndx,ndy,nnx,nny,emiss(:,:,1,1))
      call gfsub2(44,ndx,ndy,nnx,nny,emissmol(:,:,1,1))
      allocate (emiss1(0:nx1+1,0:ny1+1))
      allocate (emissmol1(0:nx1+1,0:ny1+1))
      field(0:nx+1,0:ny+1) = emiss(0:nx+1,0:ny+1,1,1)
      call b2xtvc(nx, ny, nx1, ny1,
     &        field, emiss1(0,0),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
      field(0:nx+1,0:ny+1) = emissmol(0:nx+1,0:ny+1,1,1)
      call b2xtvc(nx, ny, nx1, ny1,
     &        field, emissmol1(0,0),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
      call write_title(45,'emiss',n2)
      call eirene_neutr(45,nx1,ny1,1,emiss1,nx1,ny1,1,1,1)
      call write_title(45,'emissmol',n2)
      call eirene_neutr(45,nx1,ny1,1,emissmol1,nx1,ny1,1,1,1)
      deallocate (emiss1)
      deallocate (emissmol1)

      allocate (srcml1(0:nx1+1,0:ny1+1,nmol1))
      allocate (edissml1(0:nx1+1,0:ny1+1,nmol1,0:nstra+1))
      if(jvft44_in .ge. 960511) then
        do is=1,nmoli
          call gfsub2(44,ndx,ndy,nnx,nny,srcml(:,:,is,1))
        end do
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            if (jvft44_in.lt.20240627) then
              field(0:nx+1,0:ny+1) = srcml(0:nx+1,0:ny+1,is,1)
     .         *1.0e6_R8*vol(-1:nx,-1:ny)/qe
            else
              field(0:nx+1,0:ny+1) = srcml(0:nx+1,0:ny+1,is,1)
            end if
            call b2xtvc(nx, ny, nx1, ny1,
     &        field, srcml1(0,0,imol1(is)),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
          end if
        end do
        do is=1,nmoli
          call gfsub2(44,ndx,ndy,nnx,nny,edissml(:,:,is,0))
        end do
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            if (jvft44_in.lt.20240627) then
              field(0:nx+1,0:ny+1) = edissml(0:nx+1,0:ny+1,is,1)
     .         *1.0e6_R8*vol(-1:nx,-1:ny)
            else
              field(0:nx+1,0:ny+1) = edissml(0:nx+1,0:ny+1,is,1)
            endif
            call b2xtvc(nx, ny, nx1, ny1,
     &        field, edissml1(0,0,imol1(is),0),
     &        nncutmax, non_commensurate,
     &        nnreg, nncut, periodic_bc,
     &        jsep, jsep1, region, region1,
     &        leftcut, leftcut1, rightcut, rightcut1,
     &        bottomcut, bottomcut1, topcut, topcut1,
     &        wrk0)
          end if
        end do
      else
        srcml1 = 0.0_R8
        edissml1 = 0.0_R8
      end if
      if (nmol1.gt.0) then
        call write_title(45,'srcml',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,srcml1,nx1,ny1,nmol1,1,1)
        call write_title(45,'edissml',n2*nmol1)
        call eirene_neutr(45,nx1,ny1,nmol1,edissml1,nx1,ny1,nmol1,1,1)
      end if
      deallocate(srcml1,edissml1)

      if ((streql(solps_version,'5.0').or.streql(solps_version,'5.2'))
     &    .and.
     &    (streql(eirene_format,'old').or.streql(eirene_format,'new')))
     & then
        if (jvft44_in .ge. 20130210) then
          call gfsub2(44,ndx,ndy,nnx,nny,eneutrad(:,:,1,0))
          write(6,'(4a)') 'In this ',fort_lc,'44 version,',
     .                    ' the eneutrad data is summed over species!'
          do is = 2, natmi
            eneutrad(:,:,is,0) = 0.0_R8
          end do
        end if
      end if

      if(jvft44_in .ge. 960513) then
        nlim1 = nlimi
        nsts1 = nstsi
        read (44,'(3i6)') nlimi,nstsi,nstrai
        allocate(idum(0:nstsi+1))
        if (nlim1.ne.nlimi) then
          if (nlimi.eq.nlim1+1) then
            write(0,*) 'NLIM in '//fort_lc//'44 file is 1 '//
     ,                 'greater than NLIM in Eirene input file'
            write(0,*) 'Assuming dummy wall to be removed!'
          else
            call xerrab
     .       ('Mismatched NLIM between '//fort_lc//'44 and input file')
          end if
        end if
        if (nsts1.ne.nstsi) then
          if (nstsi.eq.nsts1+1) then
            write(0,*) 'NSTS in '//fort_lc//'44 file is 1 '//
     ,                 'greater than NSTS in Eirene input file'
            write(0,*) 'Assuming dummy time horizon to be removed.'
          else
            call xerrab
     .       ('Mismatched NSTS between '//fort_lc//'44 and input file')
          end if
        end if
        nstra1 = 0
        do istra = 1, nstrai
          if (savestratum(istra)) nstra1 = nstra1 + 1
        end do
        allocate(wldna1(nlimps,natm1,0:nstrai+1))
        allocate(ewlda1(nlimps,natm1,0:nstrai+1))
        allocate(wldnm1(nlimps,nmol1,0:nstrai+1))
        allocate(ewldm1(nlimps,nmol1,0:nstrai+1))
        write(45,'(3i6)') nlim1,nsts1,nstra1
        nnlimi=nlim1
        nnstsi=nsts1
        print '(1x,a,5i6)','nlimi,nstsi,nsts1,nstrai,nstra1:',
     *                      nlim1,nstsi,nsts1,nstrai,nstra1
        extra_time = nstsi.eq.nsts1+1
        call rdneutrs(44,wldnek,1,extra_time)
        call rdneutrs(44,wldnep,1,extra_time)
        call rdneutrs(44,wldna,natmi,extra_time)
        call rdneutrs(44,ewlda,natmi,extra_time)
        call rdneutrs(44,wldnm,nmoli,extra_time)
        call rdneutrs(44,ewldm,nmoli,extra_time)
        call write_title(45,'wldnek(0)',nlimps)
        call wrneutrs(45,wldnek,1)
        call write_title(45,'wldnep(0)',nlimps)
        call wrneutrs(45,wldnep,1)
        do is = 1, natmi
          if (iatm1(is).ne.0) then
            wldna1(:,iatm1(is),0) = wldna(:,is,0)
            ewlda1(:,iatm1(is),0) = ewlda(:,is,0)
          end if
        end do
        do is = 1, nmoli
          if (imol1(is).ne.0) then
            wldnm1(:,imol1(is),0) = wldnm(:,is,0)
            ewldm1(:,imol1(is),0) = ewldm(:,is,0)
          end if
        end do
        call write_title(45,'wldna(0)',nlimps*natm1)
        call wrneutrs(45,wldna1,natm1)
        call write_title(45,'ewlda(0)',nlimps*natm1)
        call wrneutrs(45,ewlda1,natm1)
        call write_title(45,'wldnm(0)',nlimps*nmol1)
        call wrneutrs(45,wldnm1,nmol1)
        call write_title(45,'ewldm(0)',nlimps*nmol1)
        call wrneutrs(45,ewldm1,nmol1)
c*** read the wall geometry
        call read_title(44)
        read (44,'(8f10.4)') (p1(1,ix), p1(2,ix),
     ,                        p2(1,ix), p2(2,ix), ix=1,nlimi)
        call write_title(45,'wall_geometry',4*nnlimi)
        write(45,'(8f10.4)') (p1(1,ix), p1(2,ix),
     ,                        p2(1,ix), p2(2,ix), ix=1,nlim1)
      end if
cank
cank-960727
      if(jvft44_in .ge. 960623) then
        print *,'natmi,nmoli,nioni,nplsi=',
     .           natmi,nmoli,nioni,nplsi_in
        call rdneutrs(44,wldra,natmi,extra_time)
        call rdneutrs(44,wldrm,nmoli,extra_time)
        allocate(wldra1(nlimps,natm1,0:nstrai+1))
        allocate(wldrm1(nlimps,nmol1,0:nstrai+1))
        do is = 1, natmi
          if (iatm1(is).ne.0) wldra1(:,iatm1(is),0) = wldra(:,is,0)
        end do
        do is = 1, nmoli
          if (imol1(is).ne.0) wldrm1(:,imol1(is),0) = wldrm(:,is,0)
        end do
        call write_title(45,'wldra(0)',nlimps*natm1)
        call wrneutrs(45,wldra1,natm1)
        call write_title(45,'wldrm(0)',nlimps*nmol1)
        call wrneutrs(45,wldrm1,nmol1)
      end if
      if(jvft44_in .ge. 960727) then
        if(nstrai .gt. 1) then
          do istra=1,nstrai
            call rdneutrs(44,wldnek(1,istra),1,extra_time)
            call rdneutrs(44,wldnep(1,istra),1,extra_time)
            call rdneutrs(44,wldna(:,:,istra),natmi,extra_time)
            call rdneutrs(44,ewlda(:,:,istra),natmi,extra_time)
            call rdneutrs(44,wldnm(:,:,istra),nmoli,extra_time)
            call rdneutrs(44,ewldm(:,:,istra),nmoli,extra_time)
            call rdneutrs(44,wldra(:,:,istra),natmi,extra_time)
            call rdneutrs(44,wldrm(:,:,istra),nmoli,extra_time)
          end do
          istra1=0
          do istra=1,nstrai
            if (.not.savestratum(istra)) cycle
            istra1=istra1+1
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                wldna1(:,iatm1(is),istra) = wldna(:,is,istra)
                ewlda1(:,iatm1(is),istra) = ewlda(:,is,istra)
                wldra1(:,iatm1(is),istra) = wldra(:,is,istra)
              end if
            end do
            do is = 1, nmoli
              if (imol1(is).ne.0) then
                wldnm1(:,imol1(is),istra) = wldnm(:,is,istra)
                ewldm1(:,imol1(is),istra) = ewldm(:,is,istra)
                wldrm1(:,imol1(is),istra) = wldrm(:,is,istra)
              end if
            end do
            write (stnum,'(i3)') istra1
            call write_title(45,'wldnek('//stnum//')',nlimps)
            call wrneutrs(45,wldnek(1,istra),1)
            call write_title(45,'wldnep('//stnum//')',nlimps)
            call wrneutrs(45,wldnep(1,istra),1)
            call write_title(45,'wldna('//stnum//')',nlimps*natm1)
            call wrneutrs(45,wldna1(1,1,istra),natm1)
            call write_title(45,'ewlda('//stnum//')',nlimps*natm1)
            call wrneutrs(45,ewlda1(1,1,istra),natm1)
            call write_title(45,'wldnm('//stnum//')',nlimps*nmol1)
            if (nmol1.gt.0) call wrneutrs(45,wldnm1(1,1,istra),nmol1)
            call write_title(45,'ewldm('//stnum//')',nlimps*nmol1)
            if (nmol1.gt.0) call wrneutrs(45,ewldm1(1,1,istra),nmol1)
            call write_title(45,'wldra('//stnum//')',nlimps*natm1)
            call wrneutrs(45,wldra1(1,1,istra),natm1)
            call write_title(45,'wldrm('//stnum//')',nlimps*nmol1)
            if (nmol1.gt.0) call wrneutrs(45,wldrm1(1,1,istra),nmol1)
          end do
        end if
        deallocate(wldna1,wldnm1)
        deallocate(ewlda1,ewldm1)
        deallocate(wldra1,wldrm1)
      end if
      if(jvft44_in .ge. 961228) then
        if (streql(solps_version,'5.1')) then
          call rdneutrs(44,wldpp,nfla,extra_time)
        else
          call rdneutrs(44,wldpp,nplsi_in,extra_time)
        endif
        call rdneutrs(44,wldpa,natmi,extra_time)
        call rdneutrs(44,wldpm,nmoli,extra_time)
        call rdneutrs(44,wldpeb,1,extra_time)
        call rdneutrs(44,wldspt,1,extra_time)
        if (jvft44 .ge. 20170328) then
          call rdneutrs(44,wldspta,natmi,extra_time)
          call rdneutrs(44,wldsptm,nmoli,extra_time)
        end if
        allocate(wldpp1(nlimps,npls1,0:nstrai+1))
        allocate(wldpa1(nlimps,natm1,0:nstrai+1))
        allocate(wldpm1(nlimps,nmol1,0:nstrai+1))
        allocate(wd_old(nplsi_in))
        allocate(wd_new(npls1))
        do i = 1, nlimps
          wd_old(1:nplsi_in)=wldpp(i,1:nplsi_in,0)
          call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .     wd_old,wd_new,1)
          wldpp1(i,1:npls1,0)=wd_new(1:npls1)
        end do
        do is = 1, natmi
          if (iatm1(is).ne.0) wldpa1(:,iatm1(is),0) = wldpa(:,is,0)
        end do
        do is = 1, nmoli
          if (imol1(is).ne.0) wldpm1(:,imol1(is),0) = wldpm(:,is,0)
        end do
        call write_title(45,'wldpp(0)',nlimps*npls1)
        call wrneutrs(45,wldpp1,npls1)
        call write_title(45,'wldpa(0)',nlimps*natm1)
        call wrneutrs(45,wldpa1,natm1)
        call write_title(45,'wldpm(0)',nlimps*nmol1)
        call wrneutrs(45,wldpm1,nmol1)
        call write_title(45,'wldpeb(0)',nlimps)
        call wrneutrs(45,wldpeb,1)
        call write_title(45,'wldspt(0)',nlimps)
        if (no_sputtering) wldspt(:,0) = 0.0_R8
        call wrneutrs(45,wldspt,1)
        if (jvftnew .ge. 20170328) then
          allocate(wldspta1(nlimps,natm1,0:nstrai+1))
          allocate(wldsptm1(nlimps,nmol1,0:nstrai+1))
          if (no_sputtering) then
            wldspta1 = 0.0_R8
            wldsptm1 = 0.0_R8
          else
            do is = 1, natmi
              if (iatm1(is).ne.0)
     >          wldspta1(:,iatm1(is),0) = wldspta(:,is,0)
            end do
            do is = 1, nmoli
              if (imol1(is).ne.0)
     >          wldsptm1(:,imol1(is),0) = wldsptm(:,is,0)
            end do
          end if
          call write_title(45,'wldspta(0)',nlimps*natm1)
          call wrneutrs(45,wldspta1,natm1)
          call write_title(45,'wldsptm(0)',nlimps*nmol1)
          call wrneutrs(45,wldsptm1,nmol1)
        end if
        if(nstrai .gt. 1) then
          do istra=1,nstrai
            if (streql(solps_version,'5.1')) then
              call rdneutrs(44,wldpp(:,:,istra),nfla,extra_time)
            else
              call rdneutrs(44,wldpp(:,:,istra),nplsi_in,extra_time)
            endif
            call rdneutrs(44,wldpa(:,:,istra),natmi,extra_time)
            call rdneutrs(44,wldpm(:,:,istra),nmoli,extra_time)
            call rdneutrs(44,wldpeb(1,istra),1,extra_time)
            call rdneutrs(44,wldspt(1,istra),1,extra_time)
            if (no_sputtering) wldspt(:,istra) = 0.0_R8
            if (jvft44_in .ge. 20170328) then
              call rdneutrs(44,wldspta(:,:,istra),natmi,extra_time)
              call rdneutrs(44,wldsptm(:,:,istra),nmoli,extra_time)
            end if
          end do
          istra1=0
          do istra=1,nstrai
            if (.not.savestratum(istra)) cycle
            istra1=istra1+1
            do i = 1, nlimps
              wd_old(1:nplsi_in)=wldpp(i,1:nplsi_in,istra)
              call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .         wd_old,wd_new,1)
              wldpp1(i,1:npls1,istra)=wd_new(1:npls1)
            end do
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                wldpa1(:,iatm1(is),istra) = wldpa(:,is,istra)
                if (jvftnew .ge. 20170328 .and. .not.no_sputtering) then
                  wldspta1(:,iatm1(is),istra) = wldspta(:,is,istra)
                end if
              end if
            end do
            do is = 1, nmoli
              if (imol1(is).ne.0) then
                wldpm1(:,imol1(is),istra) = wldpm(:,is,istra)
                if (jvftnew .ge. 20170328 .and. .not.no_sputtering) then
                  wldsptm1(:,imol1(is),istra) = wldsptm(:,is,istra)
                end if
              end if
            end do
            write (stnum,'(i3)') istra1
            call write_title(45,'wldpp('//stnum//')',nlimps*npls1)
            call wrneutrs(45,wldpp1(1,1,istra),npls1)
            call write_title(45,'wldpa('//stnum//')',nlimps*natm1)
            call wrneutrs(45,wldpa1(1,1,istra),natm1)
            call write_title(45,'wldpm('//stnum//')',nlimps*nmol1)
            if (nmol1.gt.0) call wrneutrs(45,wldpm1(1,1,istra),nmol1)
            call write_title(45,'wldpeb('//stnum//')',nlimps)
            call wrneutrs(45,wldpeb(1,istra),1)
            call write_title(45,'wldspt('//stnum//')',nlimps)
            call wrneutrs(45,wldspt(1,istra),1)
            if (jvftnew .ge. 20170328) then
              call write_title(45,'wldspta('//stnum//')',nlimps*natm1)
              call wrneutrs(45,wldspta1(1,1,istra),natm1)
              call write_title(45,'wldsptm('//stnum//')',nlimps*nmol1)
              if (nmol1.gt.0)
     >         call wrneutrs(45,wldsptm1(1,1,istra),nmol1)
            end if
          end do
        end if
        deallocate(wldpp1)
        deallocate(wldpa1)
        deallocate(wldpm1)
        if (jvftnew .ge. 20170328) deallocate(wldspta1,wldsptm1)
      end if
cank
      if(jvftnew.le.961228) goto 99
      if(jvft44_in .ge. 20000727) then
        call read_title(44)
        read (44,'(18i4)') (isrftype(i),i=1,nlim1)
        if (nlimi.eq.nlim1+1 .and. mod(nlim1,18).eq.0) read(44,1028)
        read (44,'(18i4)') (isrftype(nlim+i),i=1,nsts1)
        if (nstsi.eq.nsts1+1 .and. mod(nsts1,18).eq.0) read(44,1028)
        call write_title(45,'isrftype',nnlimi+nnstsi)
        write(45,'(18i4)') (isrftype(i),i=1,nlim1)
        write(45,'(18i4)') (isrftype(nlim+i),i=1,nsts1)
      end if
      if (NLWRMSH .and. (streql(solps_version,'4.3') .or.
     &                   streql(solps_version,'5.1') .or.
     &                   streql(solps_version,'iter'))) then
        if(jvft44_in .ge. 20051115) then
          call read_title(44)
          read (44,'(6e13.5)') (wlarea(i),i=1,nlim1)
          if (nlimi.eq.nlim1+1 .and. mod(nlim1,6).eq.0) read(44,1028)
          read (44,'(6e13.5)') (wlarea(nlim+i),i=1,nsts1)
          if (nstsi.eq.nsts1+1 .and. mod(nsts1,6).eq.0) read(44,1028)
          call write_title(45,'wlarea',nnlimi+nnstsi)
          write(45,'(1p,6e13.5)') (wlarea(i),i=1,nlim1)
          write(45,'(1p,6e13.5)') (wlarea(nlim+i),i=1,nsts1)
        end if
        if(jvft44_in .ge. 20060206) then
          k=0
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,natmi)
          read (44,'(6e13.5)') ((wlabsrp(j+k,i),j=1,natmi),i=1,nlimi)
          read (44,'(6e13.5)') ((wlabsrp(j+k,nlim+i),j=1,natmi),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*natmi).gt.
     .        lines_for_format(6,nsts1*natmi)) then
            do i = lines_for_format(6,nsts1*natmi)+1,
     .             lines_for_format(6,nstsi*natmi)
              read(44,1028)
            end do
          end if
          k=k+natmi
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,nmoli)
          read (44,'(6e13.5)') ((wlabsrp(j+k,i),j=1,nmoli),i=1,nlimi)
          read (44,'(6e13.5)') ((wlabsrp(j+k,nlim+i),j=1,nmoli),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*nmoli).gt.
     .        lines_for_format(6,nsts1*nmoli)) then
            do i = lines_for_format(6,nsts1*nmoli)+1,
     .             lines_for_format(6,nstsi*nmoli)
              read(44,1028)
            end do
          end if
          k=k+nmoli
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,nioni)
          read (44,'(6e13.5)') ((wlabsrp(j+k,i),j=1,nioni),i=1,nlimi)
          read (44,'(6e13.5)') ((wlabsrp(j+k,nlim+i),j=1,nioni),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*nioni).gt.
     .        lines_for_format(6,nsts1*nioni)) then
            do i = lines_for_format(6,nsts1*nioni)+1,
     .             lines_for_format(6,nstsi*nioni)
              read(44,1028)
            end do
          end if
          k=k+nioni
          call read_title(44)
          if (streql(solps_version,'5.1')) then
            read (44,'(6a13)') (eirtxt(j+k),j=1,nfla)
            read (44,'(6e13.5)') ((wlabsrp(j+k,i),j=1,nfla),i=1,nlimi)
            read (44,'(6e13.5)') ((wlabsrp(j+k,nlim+i),j=1,nfla),
     ,                                                      i=1,nsts1)
            if (lines_for_format(6,nstsi*nfla).gt.
     .          lines_for_format(6,nsts1*nfla)) then
              do i = lines_for_format(6,nsts1*nfla)+1,
     .               lines_for_format(6,nstsi*nfla)
                read(44,1028)
              end do
            end if
          else
            read (44,'(6a13)') (eirtxt(j+k),j=1,nplsi_in)
            read (44,'(6e13.5)') ((wlabsrp(j+k,i),j=1,nplsi_in),
     ,                                                      i=1,nlimi)
            read (44,'(6e13.5)') ((wlabsrp(j+k,nlim+i),j=1,nplsi_in),
     ,                                                      i=1,nsts1)
            if (lines_for_format(6,nstsi*nplsi_in).gt.
     .          lines_for_format(6,nsts1*nplsi_in)) then
              do i = lines_for_format(6,nsts1*nplsi_in)+1,
     .               lines_for_format(6,nstsi*nplsi_in)
                read(44,1028)
              end do
            end if
          endif

          allocate (eirtxt1(natm1+nmol1+nion1+npls1))
          allocate (wlabsrp1(natm1+nmol1+nion1+npls1,nlim+nsts1))
          do k = 1, natmi
            if (iatm1(k).ne.0) then
              eirtxt1(iatm1(k)) = eirtxt(k)
              wlabsrp1(iatm1(k),1:nlim+nsts1) = wlabsrp(k,1:nlim+nsts1)
            end if
          end do
          do k = 1, nmoli
            if (imol1(k).ne.0) then
              eirtxt1(natm1+imol1(k)) = eirtxt(natmi+k)
              wlabsrp1(natm1+imol1(k),1:nlim+nsts1) =
     .         wlabsrp(natmi+k,1:nlim+nsts1)
            end if
          end do
          do k = 1, nioni
            if (iion1(k).ne.0) then
              eirtxt1(natm1+nmol1+k) = eirtxt(natmi+nmoli+k)
              wlabsrp1(natm1+nmol1+iion1(k),1:nlim+nsts1) =
     .         wlabsrp(natmi+nmoli+k,1:nlim+nsts1)
            end if
          end do
          do k = 1, nplsi_in
            if (ipls1(k).ne.0) then
              eirtxt1(natm1+nmol1+nion1+ipls1(k)) =
     .         eirtxt(natmi+nmoli+nioni+k)
            end if
          end do
          do i = 1, nlimi
            wd_old(1:nplsi_in)=wlabsrp(natmi+nmoli+nioni+1:
     .                              natmi+nmoli+nioni+nplsi_in,i)
            call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .           wd_old,wd_new,2)
           wlabsrp1(natm1+nmol1+nion1+1:natm1+nmol1+nion1+npls1,i)=
     .      wd_new(1:npls1)
          end do
          do i = 1, nsts1
            wd_old(1:nplsi_in)=wlabsrp(natmi+nmoli+nioni+1:
     .                              natmi+nmoli+nioni+nplsi_in,nlim+i)
            call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .           wd_old,wd_new,2)
           wlabsrp1(natm1+nmol1+nion1+1:
     .              natm1+nmol1+nion1+npls1,nlim+i)=wd_new(1:npls1)
          end do
          k=0
          call write_title(45,'wlabsrp(A)',(nnlimi+nnstsi)*natm1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,natm1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,i),j=1,natm1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,nlim+i),j=1,natm1),
     ,                                                       i=1,nsts1)
          k=k+natm1
          call write_title(45,'wlabsrp(M)',(nnlimi+nnstsi)*nmol1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,nmol1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,i),j=1,nmol1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,nlim+i),j=1,nmol1),
     ,                                                       i=1,nsts1)
          k=k+nmol1
          call write_title(45,'wlabsrp(I)',(nnlimi+nnstsi)*nion1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,nion1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,i),j=1,nion1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,nlim+i),j=1,nion1),
     ,                                                       i=1,nsts1)
          k=k+nion1
          call write_title(45,'wlabsrp(P)',(nnlimi+nnstsi)*npls1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,npls1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,i),j=1,npls1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlabsrp1(j+k,nlim+i),j=1,npls1),
     ,                          i=1,nsts1)
          deallocate (wlabsrp1)
        end if

        if(jvft44_in .ge. 20170328) then
          k=0
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,natmi)
          read (44,'(6e13.5)') ((wlpump(j+k,i),j=1,natmi),i=1,nlimi)
          read (44,'(6e13.5)') ((wlpump(j+k,nlim+i),j=1,natmi),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*natmi).gt.
     .        lines_for_format(6,nsts1*natmi)) then
            do i = lines_for_format(6,nsts1*natmi)+1,
     .             lines_for_format(6,nstsi*natmi)
              read(44,1028)
            end do
          end if
          k=k+natmi
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,nmoli)
          read (44,'(6e13.5)') ((wlpump(j+k,i),j=1,nmoli),i=1,nlimi)
          read (44,'(6e13.5)') ((wlpump(j+k,nlim+i),j=1,nmoli),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*nmoli).gt.
     .        lines_for_format(6,nsts1*nmoli)) then
            do i = lines_for_format(6,nsts1*nmoli)+1,
     .             lines_for_format(6,nstsi*nmoli)
              read(44,1028)
            end do
          end if
          k=k+nmoli
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,nioni)
          read (44,'(6e13.5)') ((wlpump(j+k,i),j=1,nioni),i=1,nlimi)
          read (44,'(6e13.5)') ((wlpump(j+k,nlim+i),j=1,nioni),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*nioni).gt.
     .        lines_for_format(6,nsts1*nioni)) then
            do i = lines_for_format(6,nsts1*nioni)+1,
     .             lines_for_format(6,nstsi*nioni)
              read(44,1028)
            end do
          end if
          k=k+nioni
          call read_title(44)
          read (44,'(6a13)') (eirtxt(j+k),j=1,nplsi_in)
          read (44,'(6e13.5)') ((wlpump(j+k,i),j=1,nplsi_in),i=1,nlimi)
          read (44,'(6e13.5)') ((wlpump(j+k,nlim+i),j=1,nplsi_in),
     ,                                                       i=1,nsts1)
          if (lines_for_format(6,nstsi*nplsi_in).gt.
     .        lines_for_format(6,nsts1*nplsi_in)) then
            do i = lines_for_format(6,nsts1*nplsi_in)+1,
     .             lines_for_format(6,nstsi*nplsi_in)
              read(44,1028)
            end do
          end if

          allocate (wlpump1(natm1+nmol1+nion1+npls1,nlim+nsts1))
          do k = 1, natmi
            if (iatm1(k).ne.0)
     >       wlpump1(iatm1(k),1:nlim+nsts1) = wlpump(k,1:nlim+nsts1)
          end do
          do k = 1, nmoli
            if (imol1(k).ne.0)
     >       wlpump1(natm1+imol1(k),1:nlim+nsts1) =
     .        wlpump(natmi+k,1:nlim+nsts1)
          end do
          do k = 1, nioni
            if (iion1(k).ne.0)
     >       wlpump1(natm1+nmol1+iion1(k),1:nlim+nsts1) =
     .        wlpump(natmi+nmoli+k,1:nlim+nsts1)
          end do
          do i = 1, nlimi
            wd_old(1:nplsi_in)=wlpump(natmi+nmoli+nioni+1:
     .                             natmi+nmoli+nioni+nplsi_in,i)
            call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .           wd_old,wd_new,2)
           wlpump1(natm1+nmol1+nion1+1:natm1+nmol1+nion1+npls1,i)=
     .      wd_new(1:npls1)
          end do
          do i = 1, nsts1
            wd_old(1:nplsi_in)=wlpump(natmi+nmoli+nioni+1:
     .                             natmi+nmoli+nioni+nplsi_in,nlim+i)
            call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .           wd_old,wd_new,2)
           wlpump1(natm1+nmol1+nion1+1:
     .             natm1+nmol1+nion1+npls1,nlim+i)=wd_new(1:npls1)
          end do
          k=0
          call write_title(45,'wlpump(A)',(nnlimi+nnstsi)*natm1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,natm1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,i),j=1,natm1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,nlim+i),j=1,natm1),
     ,                                                       i=1,nsts1)
          k=k+natm1
          call write_title(45,'wlpump(M)',(nnlimi+nnstsi)*nmol1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,nmol1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,i),j=1,nmol1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,nlim+i),j=1,nmol1),
     ,                                                       i=1,nsts1)
          k=k+nmol1
          call write_title(45,'wlpump(I)',(nnlimi+nnstsi)*nion1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,nion1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,i),j=1,nion1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,nlim+i),j=1,nion1),
     ,                                                       i=1,nsts1)
          k=k+nion1
          call write_title(45,'wlpump(P)',(nnlimi+nnstsi)*npls1)
          write(45,'(6a13)') (eirtxt1(j+k),j=1,npls1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,i),j=1,npls1),
     ,                                                       i=1,nlim1)
          write(45,'(1p,6e13.5)') ((wlpump1(j+k,nlim+i),j=1,npls1),
     ,                                                       i=1,nsts1)
          deallocate (wlpump1)
        end if

        if (jvft44_in .ge. 20071209) then
          if (streql(solps_version,'4.3').or.
     &        streql(solps_version,'5.1').or.
     &        streql(eirene_format,'facelift')) then
            call gfsub2(44,ndx,ndy,nnx,nny,eneutrad(:,:,1,0))
            write(6,'(4a)') 'In this ',fort_lc,'44 version,',
     .                      ' the eneutrad data is summed over species!'
            do is = 2, natmi
              eneutrad(:,:,is,0) = 0.0_R8
            end do
          else
            do is = 1, natmi
              call gfsub2(44,ndx,ndy,nnx,nny,eneutrad(:,:,is,0))
            end do
          end if
          allocate(eneutrad1(0:nx1+1,0:ny1+1,natm1))
          do is = 1, natmi
            if (iatm1(is).ne.0) then
              field(0:nx+1,0:ny+1) = eneutrad(0:nx+1,0:ny+1,is,0)
              call b2xtvc(nx, ny, nx1, ny1,
     &         field, eneutrad1(0,0,iatm1(is)),
     &         nncutmax, non_commensurate,
     &         nnreg, nncut, periodic_bc,
     &         jsep, jsep1, region, region1,
     &         leftcut, leftcut1, rightcut, rightcut1,
     &         bottomcut, bottomcut1, topcut, topcut1,
     &         wrk0)
            end if
          end do
          call write_title(45,'eneutrad',n2*natm1)
          call eirene_neutr(45,nx1,ny1,natm1,eneutrad1,
     .                         nx1,ny1,natm1,1,1)
          deallocate(eneutrad1)
        end if

        if (jvft44_in .ge. 20180323) then
          do is = 1, nmoli
            call gfsub2(44,ndx,ndy,nnx,nny,emolrad(:,:,is,0))
          end do
          do is = 1, nioni
            call gfsub2(44,ndx,ndy,nnx,nny,eionrad(:,:,is,0))
          end do
          if (nmol1.gt.0) then
            allocate(emolrad1(0:nx1+1,0:ny1+1,nmol1))
            do is = 1, nmoli
              if (imol1(is).ne.0) then
                field(0:nx+1,0:ny+1) = emolrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, emolrad1(0,0,imol1(is)),
     &           nncutmax, non_commensurate, flip,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'emolrad',n2*nmol1)
            call eirene_neutr(45,nx1,ny1,nmol1,emolrad1,
     .                           nx1,ny1,nmol1,1,1)
            deallocate(emolrad1)
          end if
          if (nion1.gt.0) then
            allocate(eionrad1(0:nx1+1,0:ny1+1,nion1))
            do is = 1, nioni
              if (iion1(is).ne.0) then
                field(0:nx+1,0:ny+1) = eionrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, eionrad1(0,0,iion1(is)),
     &           nncutmax, non_commensurate, flip,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'eionrad',n2*nion1)
            call eirene_neutr(45,nx1,ny1,nion1,eionrad1,
     .                           nx1,ny1,nion1,1,1)
            deallocate(eionrad1)
          end if
        end if

        if (jvft44_in .ge. 20261124) then
          do is = 1, natmi
            call gfsub2(44,ndx,ndy,nnx,nny,eplsrad(:,:,is,0))
          end do
          if (natm1.gt.0) then
            allocate(eatmrad1(0:nx1+1,0:ny1+1,natm1))
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                field(0:nx+1,0:ny+1) = eplsrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, eplsrad1(0,0,iatm1(is)),
     &           nncutmax, non_commensurate, flip,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'eplsrad',n2*natm1)
            call eirene_neutr(45,nx1,ny1,natm1,eplsrad1,
     .                           nx1,ny1,natm1,1,1)
            deallocate(eplsrad1)
          end if
        end if


!! FIXME: When changing grid size, NCL may vary and thus arrays below need re-mapping
        if(jvft44_in .ge. 20080706) then
          call read_title(44)
          READ (44,'(12i6)') (idum(i),i=1,nstsi+1)
          eirdiag_nds_ind(1:nsts1) = idum(1:nsts1)
          eirdiag_nds_ind(nsts1+1) = idum(nstsi+1)
          call write_title(45,'eirdiag',nsts1+1)
          WRITE(45,'(12i6)') (eirdiag_nds_ind(i),i=1,nsts1+1)

          NCL=eirdiag_nds_ind(nsts1+1)-1
          IF(NCL.GT.0) THEN
            IF(.NOT.ALLOCATED(fnmti_b2)) ALLOCATE(fnmti_b2(NCL))
            call read_title(44)
            READ (44,'(12i6)') (fnmti_b2(i),i=1,NCL)
            IF(.NOT.ALLOCATED(wldna_res))
     >       ALLOCATE(wldna_res(natmi,NCL), wldnm_res(nmoli,NCL),
     .                ewlda_res(natmi,NCL), ewldm_res(nmoli,NCL),
     .                ewldt_res(NCL),
     .                ewldea_res(natmi,NCL), ewldem_res(nmoli,NCL),
     .                ewldrp_res(NCL), ewldmr_res(nmoli,NCL),
     .                wldspt_res(NCL), sarea_res(NCL),
     .                wldspta_res(natmi,NCL), wldsptm_res(nmoli,NCL),
     .                wlpump_res(nspz,NCL) )

            call read_title(44)
            READ (44,'(6e15.7)') (sarea_res(i),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((wldna_res(j,i),j=1,natmi),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((wldnm_res(j,i),j=1,nmoli),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((ewlda_res(j,i),j=1,natmi),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((ewldm_res(j,i),j=1,nmoli),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((ewldea_res(j,i),j=1,natmi),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((ewldem_res(j,i),j=1,nmoli),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') (ewldrp_res(i),i=1,NCL)
            call read_title(44)
            READ (44,'(6e15.7)') ((ewldmr_res(j,i),j=1,nmoli),i=1,NCL)
            if (jvft44_in.ge.20170228) then
              call read_title(44)
              READ (44,'(6e15.7)') (wldspt_res(i),i=1,NCL)
            end if
            if (jvft44_in.ge.20170328) then
              call read_title(44)
              READ (44,'(6e15.7)')
     .              ((wldspta_res(j,i),j=1,natmi),i=1,NCL)
              call read_title(44)
              READ (44,'(6e15.7)')
     .              ((wldsptm_res(j,i),j=1,nmoli),i=1,NCL)
              k=0
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,natmi)
              read (44,'(6e13.5)') ((wlpump_res(j+k,i),j=1,natmi),
     ,                                i=1,NCL)
              k=k+natmi
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,nmoli)
              read (44,'(6e13.5)') ((wlpump_res(j+k,i),j=1,nmoli),
     ,                                i=1,NCL)
              k=k+nmoli
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,nioni)
              read (44,'(6e13.5)') ((wlpump_res(j+k,i),j=1,nioni),
     ,                                i=1,NCL)
              k=k+nioni
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,nplsi_in)
              read (44,'(6e13.5)') ((wlpump_res(j+k,i),j=1,nplsi_in),
     ,                                i=1,NCL)
            end if
            if (jvft44_in.ge.20201006) then
              call read_title(44)
              READ (44,'(6e15.7)') (ewldt_res(i),i=1,NCL)
            end if
            allocate(wldna1res(natm1,NCL), ewlda1res(natm1,NCL),
     .               ewldea1res(natm1,NCL))
            allocate(wldnm1res(nmol1,NCL), ewldm1res(nmol1,NCL),
     .               ewldem1res(nmol1,NCL), ewldmr1res(nmol1,NCL))
            allocate(wldspta1res(natm1,NCL),wldsptm1res(nmol1,NCL))
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                wldna1res(iatm1(is),1:NCL) = wldna_res(is,1:NCL)
                ewlda1res(iatm1(is),1:NCL) = ewlda_res(is,1:NCL)
                ewldea1res(iatm1(is),1:NCL) = ewldea_res(is,1:NCL)
                wldspta1res(iatm1(is),1:NCL) = wldspta_res(is,1:NCL)
              end if
            end do
            do is = 1, nmoli
              if (imol1(is).ne.0) then
                wldnm1res(imol1(is),1:NCL) = wldnm_res(is,1:NCL)
                ewldm1res(imol1(is),1:NCL) = ewldm_res(is,1:NCL)
                ewldem1res(imol1(is),1:NCL) = ewldem_res(is,1:NCL)
                ewldmr1res(imol1(is),1:NCL) = ewldmr_res(is,1:NCL)
                if (jvftnew .ge. 20170328) then
                  if (no_sputtering) then
                    wldsptm1res(imol1(is),:) = 0.0_R8
                  else
                    wldsptm1res(imol1(is),1:NCL) = wldsptm_res(is,1:NCL)
                  end if
                end if
              end if
            end do
            call write_title(45,'fnmti_b2',ncl)
            WRITE(45,'(12i6)') (fnmti_b2(i),i=1,NCL)
            call write_title(45,'sarea_res',ncl)
            WRITE(45,'(6e15.7)') (sarea_res(i),i=1,NCL)
            call write_title(45,'wldna_res',ncl*natm1)
            WRITE(45,'(6e15.7)') ((wldna1res(j,i),j=1,natm1),i=1,NCL)
            call write_title(45,'wldnm_res',ncl*nmol1)
            WRITE(45,'(6e15.7)') ((wldnm1res(j,i),j=1,nmol1),i=1,NCL)
            call write_title(45,'ewlda_res',ncl*natm1)
            WRITE(45,'(6e15.7)') ((ewlda1res(j,i),j=1,natm1),i=1,NCL)
            call write_title(45,'ewldm_res',ncl*nmol1)
            WRITE(45,'(6e15.7)') ((ewldm1res(j,i),j=1,nmol1),i=1,NCL)
            call write_title(45,'ewldea_res',ncl*natm1)
            WRITE(45,'(6e15.7)') ((ewldea1res(j,i),j=1,natm1),i=1,NCL)
            call write_title(45,'ewldem_res',ncl*nmol1)
            WRITE(45,'(6e15.7)') ((ewldem1res(j,i),j=1,nmol1),i=1,NCL)
            call write_title(45,'ewldrp_res',ncl)
            WRITE(45,'(6e15.7)') (ewldrp_res(i),i=1,NCL)
            call write_title(45,'ewldmr_res',ncl*nmol1)
            WRITE(45,'(6e15.7)') ((ewldmr1res(j,i),j=1,nmol1),i=1,NCL)
            if (jvftnew.ge.20170228) then
              call write_title(45,'wldspt_res',ncl)
              WRITE(45,'(6e15.7)') (wldspt_res(i),i=1,NCL)
            end if
            if (jvftnew.ge.20170328) then
              call write_title(45,'wldspta_res',ncl*natm1)
              WRITE(45,'(6e15.7)')
     .              ((wldspta1res(j,i),j=1,natm1),i=1,NCL)
              call write_title(45,'wldsptm_res',ncl*nmol1)
              WRITE(45,'(6e15.7)')
     .              ((wldsptm1res(j,i),j=1,nmol1),i=1,NCL)
              allocate (wlpump1res(natm1+nmol1+nioni+npls1,NCL))
              do k = 1, natmi
                if (iatm1(k).ne.0) then
                  wlpump1res(iatm1(k),1:NCL) = wlpump_res(k,1:NCL)
                end if
              end do
              do k = 1, nmoli
                if (imol1(k).ne.0) then
                  wlpump1res(natm1+imol1(k),1:NCL) =
     .             wlpump_res(natmi+k,1:NCL)
                end if
              end do
              do k = 1, nioni
                if (iion1(k).ne.0) then
                  wlpump1res(natm1+nmol1+k,1:NCL) =
     .                     wlpump_res(natmi+nmoli+k,1:NCL)
                end if
              end do
              do i = 1, NCL
                wd_old(1:nplsi_in)=wlpump_res(natmi+nmoli+nioni+1:
     .                                     natmi+nmoli+nioni+nplsi_in,i)
                call e_bundle_transmit_r(nplsi_in,npls1,e_bundle_contr,
     .           wd_old,wd_new,2)
                wlpump1res(natm1+nmol1+nion1+1:
     .                     natm1+nmol1+nion1+npls1,i)=
     .           wd_new(1:npls1)
              end do
              k=0
              call write_title(45,'wlpump_res(A)',ncl*natm1)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,natm1)
              write(45,'(1p,6e13.5)') ((wlpump1res(j+k,i),j=1,natm1),
     ,                                                       i=1,ncl)
              k=k+natm1
              call write_title(45,'wlpump_res(M)',ncl*nmol1)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,nmol1)
              write(45,'(1p,6e13.5)') ((wlpump1res(j+k,i),j=1,nmol1),
     ,                                                       i=1,ncl)
              k=k+nmol1
              call write_title(45,'wlpump_res(I)',ncl*nion1)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,nion1)
              write(45,'(1p,6e13.5)') ((wlpump1res(j+k,i),j=1,nion1),
     ,                                                       i=1,ncl)
              k=k+nion1
              call write_title(45,'wlpump_res(P)',ncl*npls1)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,npls1)
              write(45,'(1p,6e13.5)') ((wlpump1res(j+k,i),j=1,npls1),
     ,                                                       i=1,ncl)
              deallocate (wlpump1res)
            end if
            if (jvftnew.ge.20201006) then
              call write_title(45,'ewldt_res',ncl)
              WRITE(45,'(6e15.7)') (ewldt_res(i),i=1,NCL)
            end if
            deallocate(wldna1res, ewlda1res, ewldea1res)
            deallocate(wldnm1res, ewldm1res, ewldem1res)
            deallocate(ewldmr1res)
            if (jvftnew .ge. 20170328)
     >       deallocate(wldspta1res,wldsptm1res)
          ELSE
            IS = 9
            if (jvft44_in.ge.20170228) IS = IS + 1
            if (jvft44_in.ge.20170328) IS = IS + 2
            DO I = 1, IS
              call read_title(44)
              READ (44,1028)
              WRITE(45,1028)
            END DO
            if (jvft44_in.ge.20170328) THEN
              k=0
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,natmi)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,natm1)
              READ (44,1028)
              WRITE(45,1028)
              k=k+natmi
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,nmoli)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,nmol1)
              READ (44,1028)
              WRITE(45,1028)
              k=k+nmoli
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,nioni)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,nioni)
              READ (44,1028)
              WRITE(45,1028)
              k=k+nioni
              call read_title(44)
              read (44,'(6a13)') (eirtxt(j+k),j=1,nplsi_in)
              write(45,'(6a13)') (eirtxt1(j+k),j=1,npls1)
              READ (44,1028)
              WRITE(45,1028)
            END IF
            IF (jvft44_in.ge.20201006) THEN
              call read_title(44)
              READ (44,1028)
              WRITE(45,1028)
            END IF
          END IF
          deallocate (eirtxt1)
          deallocate (wd_old, wd_new)
        end if

        if(streql(solps_version,'4.3')) goto 99
        if(jvft44_in .ge. 20081111) then
          call read_title(44)
          READ (44,'(6e15.7)') ((PDENA_INT(I,J),I=1,natmi),J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((PDENM_INT(I,J),I=1,nmoli),J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((PDENI_INT(I,J),I=1,nioni),J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((PDENA_INT_B2(I,J),I=1,natmi),
     .                                                     J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((PDENM_INT_B2(I,J),I=1,nmoli),
     .                                                     J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((PDENI_INT_B2(I,J),I=1,nioni),
     .                                                     J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((EDENA_INT(I,J),I=1,natmi),J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((EDENM_INT(I,J),I=1,nmoli),J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((EDENI_INT(I,J),I=1,nioni),J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((EDENA_INT_B2(I,J),I=1,natmi),
     .                                                     J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((EDENM_INT_B2(I,J),I=1,nmoli),
     .                                                     J=0,NSTRAI)
          call read_title(44)
          READ (44,'(6e15.7)') ((EDENI_INT_B2(I,J),I=1,nioni),
     .                                                     J=0,NSTRAI)
          allocate (
     *     pdena1int(natm1,0:nstrai), pdenm1int(nmol1,0:nstrai),
     *     pdeni1int(nion1,0:nstrai),
     *     pdena1int_b2(natm1,0:nstrai), pdenm1int_b2(nmol1,0:nstrai),
     *     pdeni1int_b2(nion1,0:nstrai),
     *     edena1int(natm1,0:nstrai), edenm1int(nmol1,0:nstrai),
     *     edeni1int(nion1,0:nstrai),
     *     edena1int_b2(natm1,0:nstrai), edenm1int_b2(nmol1,0:nstrai),
     *     edeni1int_b2(nion1,0:nstrai))
          istra = -1
          do j = 0, nstrai
            if (savestratum(j)) then
              istra = istra+1
              do is = 1, natmi
                if (iatm1(is).ne.0) then
                  pdena1int(iatm1(is),istra) = pdena_int(is,j)
                  pdena1int_b2(iatm1(is),istra) = pdena_int_b2(is,j)
                  edena1int(iatm1(is),istra) = edena_int(is,j)
                  edena1int_b2(iatm1(is),istra) = edena_int_b2(is,j)
                end if
              end do
              do is = 1, nmoli
                if (imol1(is).ne.0) then
                  pdenm1int(imol1(is),istra) = pdenm_int(is,j)
                  pdenm1int_b2(imol1(is),istra) = pdenm_int_b2(is,j)
                  edenm1int(imol1(is),istra) = edenm_int(is,j)
                  edenm1int_b2(imol1(is),istra) = edenm_int_b2(is,j)
                end if
              end do
              do is = 1, nioni
                if (iion1(is).ne.0) then
                  pdeni1int(iion1(is),istra) = pdeni_int(is,j)
                  pdeni1int_b2(iion1(is),istra) = pdeni_int_b2(is,j)
                  edeni1int(iion1(is),istra) = edeni_int(is,j)
                  edeni1int_b2(iion1(is),istra) = edeni_int_b2(is,j)
                end if
              end do
            end if
          end do
          call write_title(45,'pdena_int',(nstra1+1)*natm1)
          WRITE(45,'(6e15.7)') ((PDENA1INT(I,J),I=1,natm1),J=0,NSTRA1)
          call write_title(45,'pdenm_int',(nstra1+1)*nmol1)
          WRITE(45,'(6e15.7)') ((PDENM1INT(I,J),I=1,nmol1),J=0,NSTRA1)
          call write_title(45,'pdeni_int',(nstra1+1)*nion1)
          WRITE(45,'(6e15.7)') ((PDENI1INT(I,J),I=1,nion1),J=0,NSTRA1)
          call write_title(45,'pdena_int_b2',(nstra1+1)*natm1)
          WRITE(45,'(6e15.7)') ((PDENA1INT_B2(I,J),I=1,natm1),
     .                                                     J=0,NSTRA1)
          call write_title(45,'pdenm_int_b2',(nstra1+1)*nmol1)
          WRITE(45,'(6e15.7)') ((PDENM1INT_B2(I,J),I=1,nmol1),
     .                                                     J=0,NSTRA1)
          call write_title(45,'pdeni_int_b2',(nstra1+1)*nion1)
          WRITE(45,'(6e15.7)') ((PDENI1INT_B2(I,J),I=1,nion1),
     .                                                     J=0,NSTRA1)
          call write_title(45,'edena_int',(nstra1+1)*natm1)
          WRITE(45,'(6e15.7)') ((EDENA1INT(I,J),I=1,natm1),J=0,NSTRA1)
          call write_title(45,'edenm_int',(nstra1+1)*nmol1)
          WRITE(45,'(6e15.7)') ((EDENM1INT(I,J),I=1,nmol1),J=0,NSTRA1)
          call write_title(45,'edeni_int',(nstra1+1)*nion1)
          WRITE(45,'(6e15.7)') ((EDENI1INT(I,J),I=1,nion1),J=0,NSTRA1)
          call write_title(45,'edena_int_b2',(nstra1+1)*natm1)
          WRITE(45,'(6e15.7)') ((EDENA1INT_B2(I,J),I=1,natm1),
     .                                                     J=0,NSTRA1)
          call write_title(45,'edenm_int_b2',(nstra1+1)*nmol1)
          WRITE(45,'(6e15.7)') ((EDENM1INT_B2(I,J),I=1,nmol1),
     .                                                     J=0,NSTRA1)
          call write_title(45,'edeni_int_b2',(nstra1+1)*nion1)
          WRITE(45,'(6e15.7)') ((EDENI1INT_B2(I,J),I=1,nion1),
     .                                                     J=0,NSTRA1)
          deallocate (
     *     pdena1int, pdenm1int, pdeni1int,
     *     pdena1int_b2, pdenm1int_b2, pdeni1int_b2,
     *     edena1int, edenm1int, edeni1int,
     *     edena1int_b2, edenm1int_b2, edeni1int_b2)
        end if
      else  ! NLWRMSH
        if(streql(solps_version,'5.1')) then
          if (jvft44_in.ge.20130210) then
            call gfsub2(44,ndx,ndy,nnx,nny,eneutrad(:,:,1,0))
            write(6,'(4a)') 'In this ',fort_lc,'44 version,',
     .                      ' the eneutrad data is summed over species!'
            do is = 2, natmi
              eneutrad(:,:,is,0) = 0.0_R8
            end do
            allocate(eneutrad1(0:nx1+1,0:ny1+1,natm1))
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                field(0:nx+1,0:ny+1) = eneutrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, eneutrad1(0,0,iatm1(is)),
     &           nncutmax, non_commensurate,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'eneutrad',n2*natm1)
            call eirene_neutr(45,nx1,ny1,natm1,eneutrad1,
     .                           nx1,ny1,natm1,1,1)
            deallocate(eneutrad1)
          end if
        elseif(streql(solps_version,'4.3')) then
          if (jvft44_in.ge.20071209) then
            do is = 1, natmi
              call gfsub2(44,ndx,ndy,nnx,nny,eneutrad(:,:,is,0))
            end do
            allocate(eneutrad1(0:nx1+1,0:ny1+1,natm1))
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                field(0:nx+1,0:ny+1) = eneutrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, eneutrad1(0,0,iatm1(is)),
     &           nncutmax, non_commensurate,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'eneutrad',n2*natm1)
            call eirene_neutr(45,nx1,ny1,natm1,eneutrad1,
     .                           nx1,ny1,natm1,1,1)
            deallocate(eneutrad1)
          end if
        end if
        if(jvft44_in.ge.20180323) then
          do is = 1, nmoli
            call gfsub2(44,ndx,ndy,nnx,nny,emolrad(:,:,is,0))
          end do
          do is = 1, nioni
            call gfsub2(44,ndx,ndy,nnx,nny,eionrad(:,:,is,0))
          end do
          if (nmol1.gt.0) then
            allocate(emolrad1(0:nx1+1,0:ny1+1,nmol1))
            do is = 1, nmoli
              if (imol1(is).ne.0) then
                field(0:nx+1,0:ny+1) = emolrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, emolrad1(0,0,imol1(is)),
     &           nncutmax, non_commensurate, flip,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'emolrad',n2*nmol1)
            call eirene_neutr(45,nx1,ny1,nmol1,emolrad1,
     .                           nx1,ny1,nmol1,1,1)
            deallocate(emolrad1)
          end if
          if (nion1.gt.0) then
            allocate(eionrad1(0:nx1+1,0:ny1+1,nion1))
            do is = 1, nioni
              if (iion1(is).ne.0) then
                field(0:nx+1,0:ny+1) = eionrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, eionrad1(0,0,iion1(is)),
     &           nncutmax, non_commensurate, flip,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'eionrad',n2*nion1)
            call eirene_neutr(45,nx1,ny1,nion1,eionrad1,
     .                           nx1,ny1,nion1,1,1)
            deallocate(eionrad1)
          end if
        end if
        if(jvft44_in.ge.20261124) then
          do is = 1, natmi
            call gfsub2(44,ndx,ndy,nnx,nny,eplsrad(:,:,is,0))
          end do
          if (natm1.gt.0) then
            allocate(eplsrad1(0:nx1+1,0:ny1+1,natm1))
            do is = 1, natmi
              if (iatm1(is).ne.0) then
                field(0:nx+1,0:ny+1) = eplsrad(0:nx+1,0:ny+1,is,0)
                call b2xtvc(nx, ny, nx1, ny1,
     &           field, eplsrad1(0,0,iatm1(is)),
     &           nncutmax, non_commensurate, flip,
     &           nnreg, nncut, periodic_bc,
     &           jsep, jsep1, region, region1,
     &           leftcut, leftcut1, rightcut, rightcut1,
     &           bottomcut, bottomcut1, topcut, topcut1,
     &           wrk0)
              end if
            end do
            call write_title(45,'eplsrad',n2*natm1)
            call eirene_neutr(45,nx1,ny1,natm1,eplsrad1,
     .                           nx1,ny1,natm1,1,1)
            deallocate(eatmrad1)
          end if
        end if
      end if
      if(jvft44_in.ge.960513) nlimi = nlim1

   99 CONTINUE
 1028 format()

      if (allocated(idum)) deallocate(idum)
#endif
#endif
*  ---------------------------------------------------------------------
      close(44)
      close(45)
C
      call subend ()
      RETURN

*=======================================================================
*//END B2YT_NGREAD//

      END SUBROUTINE B2YT_NGREAD
