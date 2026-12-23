!!$**********************************************************************************
!!$                   SPECTRAL RADIATION CALCULATION SOFTWARE ~ SRCS ~
!!$**********************************************************************************
!!$
!!$                     COPYRIGHT (C) 2015 MICHAEL F. MODEST
!!$
!!$                           SCHOOL OF ENGINEERING
!!$                      UNIVERSITY OF CALIFORNIA AT MERCED
!!$
!!$	License:
!!$		This file is a part of SRCS.
!!$		Used for non-commercial purposes only.
!!$		Not to be distributed without the permission of the copyright holder
!!$
!!$**********************************************************************************
! Required V4 numerical routines ported into FDS; no external Fortran sources.
! V4 table implementation by Chaojun Wang (2016).
! Process-local elapsed-time counters, independent of MPI and the FDS module graph.
! Kept separate from RADI: these are nested costs, never subtracted from T_USED.
MODULE FSCK_TIMING
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64,REAL64
IMPLICIT NONE
PRIVATE
PUBLIC :: FSCK_TIMER_START,FSCK_TIMER_STOP,FSCK_GET_TIMERS,FSCK_TIMER_NN,FSCK_TIMER_TABLE
INTEGER, PARAMETER :: FSCK_TIMER_NN=1,FSCK_TIMER_TABLE=2
REAL(REAL64) :: SECONDS(2)=0._REAL64
INTEGER(INT64) :: CALLS(2)=0_INT64,STATES(2)=0_INT64
CONTAINS
SUBROUTINE FSCK_TIMER_START(TICK)
INTEGER(INT64), INTENT(OUT) :: TICK
CALL SYSTEM_CLOCK(COUNT=TICK)
END SUBROUTINE
SUBROUTINE FSCK_TIMER_STOP(KIND,TICK,NSTATES)
INTEGER, INTENT(IN) :: KIND,NSTATES
INTEGER(INT64), INTENT(IN) :: TICK
INTEGER(INT64) :: NOW,RATE,MAXIMUM,ELAPSED
CALL SYSTEM_CLOCK(COUNT=NOW,COUNT_RATE=RATE,COUNT_MAX=MAXIMUM)
ELAPSED=NOW-TICK
IF (NOW<TICK) ELAPSED=(MAXIMUM-TICK)+NOW+1_INT64
IF (RATE>0) SECONDS(KIND)=SECONDS(KIND)+REAL(ELAPSED,REAL64)/REAL(RATE,REAL64)
CALLS(KIND)=CALLS(KIND)+1_INT64
STATES(KIND)=STATES(KIND)+INT(NSTATES,INT64)
END SUBROUTINE
SUBROUTINE FSCK_GET_TIMERS(TIMES,COUNTS,SAMPLES)
REAL(REAL64), INTENT(OUT) :: TIMES(2)
INTEGER(INT64), INTENT(OUT) :: COUNTS(2),SAMPLES(2)
TIMES=SECONDS; COUNTS=CALLS; SAMPLES=STATES
END SUBROUTINE
END MODULE FSCK_TIMING

MODULE FSCK_V4_ROUTINES
USE FSCK_TIMING
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
IMPLICIT NONE
PRIVATE
INTEGER, PARAMETER :: dp=KIND(1D0), CO2=1,H2O=2,CO=3
TYPE GASMIXINFO
 REAL(8) :: P,T,xCO2,xH2O,xCO,xCH4,xC2H4,fv
END TYPE
CHARACTER(150) :: V4PATH=''
PUBLIC :: GASMIXINFO,V4PATH,LOADINTOMEM,FSK_V4_TABLE,GET_KA,QUADGEN2,K_INTERP,A_INTERP,AFUN
integer,parameter :: nPDB=34,nTgDB=28,nxco2DB=10,nxh2oDB=13,nxcoDB=6,nfvDB=4,NDB=32,Nq=32,Ndm=7
real(8),parameter :: PDB(nPDB)=(/0.1d0,0.2d0,0.3d0,0.4d0,0.5d0,0.7d0,1.d0,2.d0,3.d0,4.d0,5.d0,6.d0,7.d0, &
                                 8.d0,9.d0,10.d0,11.d0,12.d0,13.d0,14.d0,15.d0,20.d0,25.d0,30.d0,35.d0, &
                                 40.d0,45.d0,50.d0,55.d0,60.d0,65.d0,70.d0,75.d0,80.d0/)
real(8),parameter :: xCO2DB(nxco2DB)=(/0.d0,0.01d0,0.02d0,0.03d0,0.04d0,0.05d0,0.25d0,0.5d0,0.75d0,1.d0/)
real(8),parameter :: xH2ODB(nxh2oDB)=(/0.d0,0.01d0,0.02d0,0.03d0,0.04d0,0.05d0,0.1d0,0.15d0,0.2d0,0.25d0,0.5d0,0.75d0,1.d0/)
real(8),parameter :: xCODB(nxcoDB)=(/0.d0,0.01d0,0.05d0,0.1d0,0.25d0,0.5d0/)
real(8),parameter :: fvDB(nfvDB)=(/0.d0,1.d-7,1.d-6,1d-5/)
real(8),parameter :: dT=100.d0,dTg=100.d0,cmin=1d-3,xmin=1d-7,fvmin=1d-9

TYPE kvalues
  REAL(4),dimension(Nq) :: values=0.d0
END TYPE kvalues

TYPE(kvalues),allocatable :: kq(:,:,:,:,:,:,:)
integer :: nP, nTg, nT, nfv, nxco2, nxh2o, nxco
real(8),dimension(:),allocatable :: P, Tg, T, fv, xCO2, xH2O, xCO


CONTAINS

subroutine fsk_v4_table (Mix_Info,Mix_Inforef,Nq, k, a, g, gFSK, wFSK, NoPDB)

type(GasMixInfo),intent(in) :: Mix_Info,Mix_Inforef
integer, intent(in) :: Nq, NoPDB
real(8), dimension(Nq), intent(inout) :: k, a, g
real(8), dimension(NoPDB), intent(in) :: gFSK,wFSK
real(8), dimension(NoPDB) :: kpre, apre

call get_ka(Mix_Info,Mix_Inforef%T,gFSK,wFSK,kpre,apre)

call k_interp(NoPDB, gFSK, kpre,Nq, g, k)
call a_interp(NoPDB, gFSK, apre,Nq, g, a)

end subroutine fsk_v4_table

subroutine loadIntoMem(Pm,Tmax,xmax,fvmax,ERROR)
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! function to open FSK look-up table
! currently table includes CO2,H2O and CO
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

implicit none

  real(8),intent(in) :: Pm(2),Tmax,xmax(3),fvmax

  ! local variables
  integer :: fK,ios,record_length
  character(*),intent(out) :: ERROR
  character(256) :: io_message
  integer :: iP,ifv,ixco2,ixh2o,ixco,iTg,iT,iq
  integer :: i,iPmax,iPmin,iTmax,id
  real(4) :: kDB(NDB+1)
  character(250) :: fNamek, fileNamek
  character(7) :: soot_tag



  ERROR=""
  inquire(iolength=record_length) kDB

  ! Determine index of minimum and maximum pressures
  call detmID(PDB,Pm(1),iPmin)
  call detmID(PDB,Pm(2),iPmax)
  if (iPmin==iPmax) then
    if ((Pm(2)-Pm(1))<=cmin) then
      if ((Pm(1)-PDB(iPmin))/(PDB(iPmin+1)-PDB(iPmin))<=cmin) then
        nP=1
      elseif ((Pm(1)-PDB(iPmin))/(PDB(iPmin+1)-PDB(iPmin))>=1.d0-cmin) then
        nP=1; iPmin=iPmin+1; iPmax=iPmin
      else
        nP=2; iPmax=iPmax+1
      endif
    else
      nP=2; iPmax=iPmax+1
    endif
  else
    iPmax=iPmax+1; nP=iPmax-iPmin+1
  endif
  if (allocated(P)) deallocate(P)
  allocate(P(nP))
  P(:)=PDB(iPmin:iPmax)

  ! Determine index of maximum temperature
  iTmax=min(nTgDB,int((Tmax-300.d0)/dTg)+2)
  nTg=iTmax; nT=nTg
  if (allocated(Tg)) deallocate(Tg)
  if (allocated(T)) deallocate(T)
  allocate(Tg(nTg), T(nT))
  do i=1,nTg
    Tg(i)=300.d0+(i-1)*dTg
    T(i)=300.d0+(i-1)*dT
  enddo

  ! Determine index of maximum mole fractions and soot volume fraction
  call maxID(xCO2DB,xmax(CO2),nxco2,.true.); nxco2=min(nxco2,nxco2DB)
  call maxID(xH2ODB,xmax(H2O),nxh2o,.true.); nxh2o=min(nxh2o,nxh2oDB)
  call maxID(xCODB,xmax(CO),nxco,.true.); nxco=min(nxco,nxcoDB)
  call maxID(fvDB,fvmax,nfv,.false.); nfv=min(nfv,nfvDB)
  if (allocated(xCO2)) deallocate(xCO2)
  if (allocated(xH2O)) deallocate(xH2O)
  if (allocated(xCO)) deallocate(xCO)
  if (allocated(fv)) deallocate(fv)
  allocate(xCO2(nxco2), xH2O(nxh2o), xCO(nxco), fv(nfv))
  xCO2(:)=xCO2DB(1:nxco2)
  xH2O(:)=xH2ODB(1:nxh2o)
  xCO(:)=xCODB(1:nxco)
  fv(:)=fvDB(1:nfv)

  ! Clear and allocate arrays
  if (allocated(kq)) deallocate(kq)
  allocate(kq(nP,nfv,nxco2,nxh2o,nxco,nTg,nT))

  ! Load k-values into arrays
  do iP=1,nP
    do ifv=1,nfv
      ! Leave room for a sign, then remove padding before STRPAD handles the filename.
      ! This preserves V4 tags such as 0.E+00 and 1.E-07 without a narrow ES field.
      write(soot_tag,'(ES7.0E2)') fv(ifv)
      do ixco2=1,nxco2
        do ixh2o=1,nxh2o
          do ixco=1,nxco
            write(fNamek,91) P(iP),P(iP),xCO2(ixco2),xH2O(ixh2o),xCO(ixco),trim(adjustl(soot_tag))
            call strpad(fNamek)
            fileNamek= ADJUSTL(ADJUSTR(v4Path)//ADJUSTL(fNamek))
            open(newunit=fK,file=fileNamek,form='unformatted',access='direct',recl=record_length, &
                 status='old',action='read',iostat=ios,iomsg=io_message)
            if (ios/=0) then
              ERROR='FSCK cannot open '//trim(fileNamek)//': '//trim(io_message)
              deallocate(kq)
              return
            endif
            do iTg=1,nTg
              id=nTgDB*(iTg-1)
              do iT=1,nT
                id=id+1
                read(fK,rec=id,iostat=ios,iomsg=io_message) kDB
                if (ios/=0) then
                  ERROR='FSCK cannot read '//trim(fileNamek)//': '//trim(io_message)
                  close(fK)
                  deallocate(kq)
                  return
                endif
                do iq=1,Nq
                  kq(iP,ifv,ixco2,ixh2o,ixco,iTg,iT)%values(iq)=kDB(1+(iq-1)*NDB/Nq)
                enddo
              enddo !iT
            enddo !iTg
            close(fK)
          enddo !ixco
        enddo !ixh2o
      enddo !ixco2
    enddo !ifv
  enddo !iP

  !write(*,*) 'Loading k-values >>> successful'

  91 FORMAT('/',F4.1,'/','P.',F4.1,'_CO2.',F4.2,'_H2O.',F4.2,'_CO.', F4.2,'_fv.',A,'_k.dat')

  return

end subroutine loadIntoMem

subroutine get_ka(Mix_Info,Tref,gq,wq,k,a)
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! subroutine to calculate the k-values and a-values for a given state
! by data interpolation using NEW DEVELOPED look-up table
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

implicit none

  TYPE(GasMixInfo),INTENT(IN) :: Mix_Info ! Local mixture information
  real(8),intent(in) :: Tref ! reference temperature
  real(8),dimension(Nq),intent(in) :: gq,wq !quadrature points
  real(8),dimension(Nq),intent(out) :: k,a ! k-values and a-values

  real(8),dimension(Nq) :: kll,gql ! Note that gql is useless

  ! get k-values
  call get_k(Mix_Info,Tref,k)

  ! get a-values
  call get_k(Mix_Info,Mix_Info%T,kll)
  call afun(gq, k, gq, kll, gql, wq, a)

  return

end subroutine get_ka

subroutine get_k(Mix_Info,Tref,k)
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! subroutine to calculate the k-values for a given state
! by data interpolation using NEW DEVELOPED look-up table
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

implicit none

  TYPE(GasMixInfo),INTENT(IN) :: Mix_Info ! Local mixture information
  real(8),intent(in) :: Tref ! reference temperature
  real(8),dimension(Nq),intent(out) :: k ! k-values

  integer :: iP,ifv,ixco2,ixh2o,ixco,iTg,iT
  real(8) :: we,wP,wfv,wxco2,wxh2o,wxco,wTg,wT
  ! local variables
  integer :: grid(Ndm,2),lp(Ndm)
  real(8) :: coef(Ndm)
  INTEGER(INT64) :: TIMER_TICK

  CALL FSCK_TIMER_START(TIMER_TICK)
  ! initialization of output data
  k=0.d0; grid=0; coef=0.d0

  call coef_setup(Mix_Info,Tref,grid,coef)
  call detmLP(coef,lp)

  do iP=1,lp(1)
    if (iP==1) then; wP=1.d0-coef(1)
    else; wP=coef(1); endif
    do ifv=1,lp(2)
      if (ifv==1) then; wfv=1.d0-coef(2)
      else; wfv=coef(2); endif
      do ixco2=1,lp(3)
        if (ixco2==1) then; wxco2=1.d0-coef(3)
        else; wxco2=coef(3); endif
        do ixh2o=1,lp(4)
          if (ixh2o==1) then; wxh2o=1.d0-coef(4)
          else; wxh2o=coef(4); endif
          do ixco=1,lp(5)
            if (ixco==1) then; wxco=1.d0-coef(5)
            else; wxco=coef(5); endif
            do iTg=1,lp(6)
              if (iTg==1) then; wTg=1.d0-coef(6)
              else; wTg=coef(6); endif
              do iT=1,lp(7)
                if (iT==1) then; wT=1.d0-coef(7)
                else; wT=coef(7); endif

                !calculate weight
                we=wP*wfv*wxco2*wxh2o*wxco*wTg*wT

                !calculate k-values
                k(1:Nq)=k(1:Nq)+we*kq(grid(1,iP),grid(2,ifv),grid(3,ixco2),grid(4,ixh2o),grid(5,ixco),grid(6,iTg),grid(7,iT)) &
                                   %values(1:Nq)

              enddo !iT
            enddo !iTg
          enddo !ixco
        enddo !ixh2o
      enddo !ixco2
    enddo !ifv
  enddo !iP

  CALL FSCK_TIMER_STOP(FSCK_TIMER_TABLE,TIMER_TICK,1)
  return

end subroutine get_k

subroutine coef_setup(Mix_Info,Tref,grid,coef)
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! find the interpolation grid and coefficients in composition vaiables space
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

IMPLICIT NONE

  TYPE(GasMixInfo),INTENT(IN):: Mix_Info ! gas mixture information
  REAL(8),INTENT(IN) ::  Tref ! reference temperature
  INTEGER,INTENT(OUT) :: grid(Ndm,2) ! grid
  REAL(8),INTENT(OUT) :: coef(Ndm) ! coefficients

  grid=0; coef=0.d0

  ! Pressure index
  if (nP==1) then
    grid(1,1)=1; coef(1)=0.d0
  else
    call detmID(P,Mix_Info%P,grid(1,1))
    grid(1,2)=grid(1,1)+1
    coef(1)=(Mix_Info%P-P(grid(1,1)))/(P(grid(1,2))-P(grid(1,1)))
  endif

  ! fv index
  if (nfv==1) then
    grid(2,1)=1; coef(2)=0.d0
  else
    call detmID(fv,Mix_Info%fv,grid(2,1))
    grid(2,2)=grid(2,1)+1
    coef(2)=(Mix_Info%fv-fv(grid(2,1)))/(fv(grid(2,2))-fv(grid(2,1)))
  endif

  ! CO2 index
  if (nxco2==1) then
    grid(3,1)=1; coef(3)=0.d0
  else
    call detmID(xCO2,Mix_Info%xCO2,grid(3,1))
    grid(3,2)= grid(3,1)+1
    coef(3)=(Mix_Info%xCO2-xCO2(grid(3,1)))/(xCO2(grid(3,2))-xCO2(grid(3,1)))
  endif

  ! H2O index
  if (nxh2o==1) then
    grid(4,1)=1; coef(4)=0.d0
  else
    call detmID(xH2O,Mix_Info%xH2O,grid(4,1))
    grid(4,2)= grid(4,1)+1
    coef(4)=(Mix_Info%xH2O-xH2O(grid(4,1)))/(xH2O(grid(4,2))-xH2O(grid(4,1)))
  endif

  ! CO index
  if (nxco==1) then
    grid(5,1)=1; coef(5)=0.d0
  else
    call detmID(xCO,Mix_Info%xCO,grid(5,1))
    grid(5,2)= grid(5,1)+1
    coef(5)=(Mix_Info%xCO-xCO(grid(5,1)))/(xCO(grid(5,2))-xCO(grid(5,1)))
  endif

  ! Local temperature index
  grid(6,1)= 1+INT((Mix_Info%T-Tg(1))/dTg)
  grid(6,1)= MAX(grid(6,1),1); grid(6,1)= MIN(grid(6,1),nTg-1)
  grid(6,2)= grid(6,1)+1
  coef(6)=(Mix_Info%T-Tg(grid(6,1)))/dTg

  ! Reference temperature index
  grid(7,1)= 1+INT((Tref-T(1))/dT)
  grid(7,1)= MAX(grid(7,1),1); grid(7,1)= MIN(grid(7,1),nT-1)
  grid(7,2)= grid(7,1)+1
  coef(7)=(Tref-T(grid(7,1)))/dT

  return

end subroutine coef_setup

subroutine maxID(arr,val,id,isGas)

implicit none

  real(8),dimension(:),intent(in) :: arr
  real(8),intent(in) :: val
  integer,intent(out) :: id
  logical,intent(in) :: isGas

  integer :: i,imax
  real(8) :: valmin

  if (isGas) then
    valmin=xmin
  else
    valmin=fvmin
  endif

  if (val<=valmin) then
    id=1
  else
    call detmID(arr,val,id); id=id+1
  endif

  return

end subroutine maxID

subroutine detmLP(arr,val)
  implicit none

  real(8),dimension(:),intent(in) :: arr
  integer,dimension(size(arr)),intent(out) :: val

  integer :: i

  do i=1,size(arr)
    if (arr(i)<=cmin) then; val(i)=1
    else; val(i)=2; endif
  enddo

end subroutine detmLP

subroutine detmID(arr,val,id)
  implicit none

  real(8),dimension(:),intent(in) :: arr
  real(8),intent(in) :: val
  integer,intent(out) :: id

  integer :: lef,rig,mid

  if (val>=arr(size(arr))) then
    id=size(arr)-1
  elseif (val<=arr(1)) then
    id=1
  else
    lef=1; rig=size(arr); mid=(lef+rig)/2
    do while (rig>lef+1)
      IF (val< arr(mid)) THEN
        rig= mid
      ELSE
        lef= mid
      END IF
      mid= (lef+rig)/2
    END DO
    id=lef
  endif

end subroutine detmID

! Routines from quadlib.f90
!!$**********************************************************************************
!!$                   SPECTRAL RADIATION CALCULATION SOFTWARE ~ SRCS ~
!!$**********************************************************************************
!!$
!!$                     COPYRIGHT (C) 2013 MICHAEL F. MODEST
!!$
!!$                           SCHOOL OF ENGINEERING
!!$                      UNIVERSITY OF CALIFORNIA AT MERCED
!!$
!!$	License:
!!$		This file is a part of SRCS.
!!$		Used for non-commercial purposes only.
!!$		Not to be distributed without the permission of the copyright holder
!!$
!!$**********************************************************************************
!**********************************************************************************************************
!
!**********************************************************************************************************

SUBROUTINE quadgen2(Cheb2,g,w,NoP,alpha) ! quadrature open at both ends
  IMPLICIT NONE
  LOGICAL,INTENT(IN)    :: Cheb2
  INTEGER,INTENT(IN)    :: NoP
  REAL(8),INTENT(IN),optional    :: alpha  ! transformation factor
  REAL(8),INTENT(OUT)   :: g(NoP),w(NoP)
!local variables
  REAL(8) :: gg(2*NoP),ww(2*NoP),dummy
  INTEGER(2) :: i

    CALL gaucheb2(gg,ww,2*NoP)
    g= -gg(NoP+1:2*NoP)
    w= ww(NoP+1:2*NoP)
    IF ((.not.Cheb2).and.(.not. PRESENT(alpha))) THEN                ! transformation on Gauss-Chebyshev2 quadrature
      DO i=1, NoP
        w(i)= 1.5d0*SQRT(1.d0-g(i))*w(i)
        g(i)= 1.d0-(1.d0-g(i))**1.5
      ENDDO
    ELSEIF((.not.Cheb2).and.(PRESENT(alpha))) THEN
      DO i= 1, NoP
        w(i)= alpha*w(i)*(1.d0-g(i))**(alpha-1.d0)
        g(i)= 1.d0-(1.d0-g(i))**alpha
      ENDDO
    ENDIF
    dummy= SUM(w(1:NoP))
    w(1:NoP)=w(1:NoP)/dummy
END SUBROUTINE quadgen2

SUBROUTINE gaucheb2(x,w,n)
IMPLICIT NONE
  INTEGER :: n
  DOUBLE PRECISION,PARAMETER :: PI= 3.1415926535897932384626
  REAL(8) :: x(n),w(n)
  DOUBLE PRECISION :: theta, sum
  INTEGER :: m,k
!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx> By: Anquan Wang <xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx!
! DISCRIPTION:                                                                                       !
!   Calculate the zeros and weights of Tchebysheff polynomial of 2nd kind                            !
!   The zeros can be used as abscissas of Gaussian quadrature which are distributed between (-1,1)   !
!   The integral can be evaluated in the form:                                                       !
!                         Integral(f(x)*dx)= Sum(Wi*f(xi))                                           !
!----------------------------------------------------------------------------------------------------!
! PARAMETERS:                                                                                        !
!   n    -> the degree of Tchebyscheff polynomial of 2nd kind                                        !
!   x(n) -> the array of abscissas                                                                   !
!   w(n) -> the array of weights                                                                     !
!----------------------------------------------------------------------------------------------------!
! MEMO:                                                                                              !
!   P. J. Davis and P. Rabinowitz, Methods of Numerical Integration, 2nd edt, pp85, eqn(2.5.5.6,.8)  !
!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx> 2003-06-02 <xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx!
  DO k= 1,(n+1)/2
    theta= REAL(k)*PI/(n+1.d0)
    x(k)= DCOS(theta)
    sum= 0.d0
    DO m= 1,(n+1)/2
      sum= sum+DSIN((2*m-1)*theta)/(2.d0*m-1.d0)
    ENDDO
    w(k)= 4.d0*DSIN(theta)*sum/(n+1.d0)
    x(n+1-k)= -x(k)
    w(n+1-k)= w(k)
  ENDDO
END SUBROUTINE gaucheb2

! Routines from fskTable.f90
!!$**********************************************************************************
!!$                   SPECTRAL RADIATION CALCULATION SOFTWARE ~ SRCS ~
!!$**********************************************************************************
!!$
!!$                     COPYRIGHT (C) 2015 MICHAEL F. MODEST
!!$
!!$                           SCHOOL OF ENGINEERING
!!$                      UNIVERSITY OF CALIFORNIA AT MERCED
!!$
!!$	License:
!!$		This file is a part of SRCS.
!!$		Used for non-commercial purposes only.
!!$		Not to be distributed without the permission of the copyright holder
!!$
!!$**********************************************************************************

SUBROUTINE k_interp(nxy ,xx,yy, ni, xi,yi )

 IMPLICIT NONE
 INTEGER,INTENT(in) :: nxy, ni
 REAL(8),DIMENSION(nxy),INTENT(in) :: xx, yy
 REAL(8),DIMENSION(ni),INTENT(in) :: xi
 REAL(8),DIMENSION(ni),INTENT(out) :: yi

 INTEGER :: i, iq, ibgn
 REAL(8) :: dx

 ibgn=1
 DO iq= 1, ni

    ! constant extrapolate
    IF (xi(iq) < xx(1)) THEN
      yi(iq) = yy(1); cycle
    !ELSE IF (xi(iq) >= xx(nxy)) THEN
    !  yi(iq:ni)=yy(nxy); exit
    !END IF
    ! Not constant extrapolate
    elseif (xi(iq)>=xx(nxy)) then
      dx=xx(nxy)-xx(nxy-1)
      yi(iq)=yy(nxy)+(yy(nxy)-yy(nxy-1))*(xi(iq)-xx(nxy))/dx
      cycle
    endif

    DO i=ibgn, nxy
       IF (xx(i) > xi(iq) ) THEN ! this means xx(i-1)<=xi(iq)<xx(i)
      dx = xx(i)-xx(i-1)
          if (abs(dx)<tiny(xx)) then
        yi(iq)=yy(i-1)
      else
            yi(iq)= yy(i-1) + ( yy(i)-yy(i-1) ) * ( xi(iq)-xx(i-1) ) /dx
            ibgn=i
            EXIT
          endif
       END IF

    END DO ! i
 END DO ! iq

 RETURN
end subroutine

SUBROUTINE a_interp(nxy ,xx,yy, ni, xi,yi )

 IMPLICIT NONE
 INTEGER,INTENT(in) :: nxy, ni
 REAL(8),DIMENSION(nxy),INTENT(in) :: xx, yy
 REAL(8),DIMENSION(ni),INTENT(in) :: xi
 REAL(8),DIMENSION(ni),INTENT(out) :: yi

 INTEGER :: i, iq, ibgn
 REAL(8) :: dx

 ibgn=1
 DO iq= 1, ni

    ! constant extrapolate
    IF (xi(iq) < xx(1)) THEN
      yi(iq) = yy(1); cycle
    !ELSE IF (xi(iq) >= xx(nxy)) THEN
    !  yi(iq:ni)=yy(nxy); exit
    !END IF
    ! Not constant extrapolate
    elseif (xi(iq)>=xx(nxy)) then
      dx=xx(nxy)-xx(nxy-1)
      yi(iq)=yy(nxy)+(yy(nxy)-yy(nxy-1))*(xi(iq)-xx(nxy))/dx
      if (yi(iq)<0.d0) yi(iq)=yi(iq-1)
      cycle
    endif

    DO i=ibgn, nxy
       IF (xx(i) > xi(iq) ) THEN ! this means xx(i-1)<=xi(iq)<xx(i)
      dx = xx(i)-xx(i-1)
          if (abs(dx)<tiny(xx)) then
        yi(iq)=yy(i-1)
      else
            yi(iq)= yy(i-1) + ( yy(i)-yy(i-1) ) * ( xi(iq)-xx(i-1) ) /dx
            ibgn=i
            EXIT
          endif
       END IF

    END DO ! i
 END DO ! iq

 RETURN
end subroutine

! Routines from libJCai.f90
!!$**********************************************************************************
!!$                   SPECTRAL RADIATION CALCULATION SOFTWARE ~ SRCS ~
!!$**********************************************************************************
!!$
!!$                     COPYRIGHT (C) 2013 MICHAEL F. MODEST
!!$
!!$                           SCHOOL OF ENGINEERING
!!$                      UNIVERSITY OF CALIFORNIA AT MERCED
!!$
!!$	License:
!!$		This file is a part of SRCS.
!!$		Used for non-commercial purposes only.
!!$		Not to be distributed without the permission of the copyright holder
!!$
!!$**********************************************************************************

subroutine linearInterpMono(nxy, xx, yy, ni, xi, yi)
! simple linear interpolation using closest points
! constant value for extrapolation
! assume xx and xi are monotonically increasing
! (1) It is assumed that xx is in ascendant order, which is typical for
!     linear interpolation
! (2) xi is also assumed to be in ascendant order, which improves search
!     speed
! (3) Constant extrapolation using two boundary values.
integer, intent(in) :: nxy, ni
integer, parameter :: dp = kind(1.d0)
real(dp), dimension(nxy), intent(in) :: xx, yy
real(dp), dimension(ni), intent(in) :: xi
real(dp), dimension(ni), intent(out) :: yi
integer :: i, n
n = 1
loopi:do i = 1, ni
  do while (xi(i).ge.xx(n))
    ! xi(i) is not in interval xx(n-1) to xx(n)
    n = n + 1 ! then move to next interval
    if (n .gt. nxy) then ! xi(i) is larger than the largest xx
      ! out of bound and use constant value
      yi(i:ni) = yy(nxy)
      exit loopi ! no need to perform further calculation
    end if
  end do
  ! now xi(i) is between xx(n-1) and xx(n), except xi(i) is smaller than xx(1)
  if (n.eq.1) then
    ! xi(i) is smaller than the smallest of xx
    yi(i) = yy(1)
  else
    yi(i) = yy(n)+(yy(n-1)-yy(n))*(xi(i)-xx(n))/(xx(n-1)-xx(n))
  end if
end do loopi
end subroutine linearInterpMono

subroutine afun(grr,krr, grc,krc, g, w,a)
real(dp), dimension(:), intent(in) :: grr, grc, g
real(dp), dimension(size(grr,1)), intent(in) :: krr
real(dp), dimension(size(grc,1)), intent(in) :: krc
real(dp), dimension(size(g,1)), intent(in) :: w
real(dp), dimension(size(g,1)), intent(out) :: a
! internal
real(dp), dimension(0:size(g,1)) :: gb, gq, kq ! bounds
integer :: iq, nq, nrr,nrc
nq = size(g,1); nrr = size(grr,1); nrc = size(grc,1)
gb(0)=0.d0
do iq=1,nq
    gb(iq) = gb(iq-1)+w(iq)
enddo
call linearInterpMono(nrr, grr, krr, nq, gb(1:), kq(1:))
call linearInterpMono(nrc, krc, grc, nq, kq(1:), gq(1:))
gq(0)=0.d0
a=(gq(1:nq)-gq(0:nq-1))/w
end subroutine

! Routines from commonRoutines.f90
!!$**********************************************************************************
!!$                   SPECTRAL RADIATION CALCULATION SOFTWARE ~ SRCS ~
!!$**********************************************************************************
!!$
!!$                     COPYRIGHT (C) 2013 MICHAEL F. MODEST
!!$
!!$                           SCHOOL OF ENGINEERING
!!$                      UNIVERSITY OF CALIFORNIA AT MERCED
!!$
!!$	License:
!!$		This file is a part of SRCS.
!!$		Used for non-commercial purposes only.
!!$		Not to be distributed without the permission of the copyright holder
!!$
!!$**********************************************************************************
!!$ common routines needed by all spectral modules

! Standalone subset: original strpad routine, unchanged.

subroutine strpad(st)
   integer i
   character,intent(inout)::st*(*)
   i = len_trim(st)
   do while (i .gt. 0)
    if (st(i:i) .eq. ' ') st(i:i)='0'
    i = i - 1
   enddo
   return
end subroutine strpad

END MODULE FSCK_V4_ROUTINES

! FDS adapter for V4 full-spectrum correlated-k database and ONNX NN backends.
! TABLE support is built in; ONNX Runtime support is optional.
MODULE FSCK_DATABASE
USE FSCK_TIMING
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: REAL64,INT64,ERROR_UNIT
USE, INTRINSIC :: ISO_C_BINDING
USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
USE FSCK_V4_ROUTINES, ONLY: GASMIXINFO,V4PATH,LOADINTOMEM,FSK_V4_TABLE,GET_KA,QUADGEN2,A_INTERP,K_INTERP,AFUN
IMPLICIT NONE
PRIVATE
PUBLIC :: FSCK_INIT, FSCK_PROPERTIES, FSCK_EMISSION_FRACTIONS, FSCK_NQUAD, FSCK_PATH, FSCK_TREF, &
          FSCK_PRESSURE_LIMITS, FSCK_GAS_MAX, FSCK_SOOT_MAX, FSCK_G, FSCK_W
PUBLIC :: FSCK_BACKEND,FSCK_NN_MODEL_FILE,FSCK_NN_MODEL_NAME,FSCK_NN_PRESSURE_UNIT
PUBLIC :: FSCK_COMPARE_NN,FSCK_COMPARE_MODEL_FILES,FSCK_COMPARE_MODEL_NAMES,FSCK_COMPARE_STRIDE,FSCK_COMPARE_INTERVAL
PUBLIC :: FSCK_COMPARE_START,FSCK_COMPARE_RECORD,FSCK_EMISSION_FRACTIONS_BATCH
PUBLIC :: FSCK_TABLE_FIXED_PRESSURE
PUBLIC :: FSCK_NN_FIXED_PRESSURE,FSCK_COMPARE_FIXED_PRESSURES,FSCK_NN_BATCH_SIZE,FSCK_PROPERTIES_BATCH
PUBLIC :: NN_DISTRIBUTION,NN_DISTRIBUTIONS
PUBLIC :: FSCK_NN_RUNNING_MAX
LOGICAL :: FSCK_NN_RUNNING_MAX=.FALSE.
INTEGER :: FSCK_NN_BATCH_SIZE=128
! Fixed inference pressure in bar; zero retains the actual cell pressure.
REAL(REAL64) :: FSCK_TABLE_FIXED_PRESSURE=0._REAL64 ! bar; zero uses actual pressure
REAL(REAL64) :: FSCK_NN_FIXED_PRESSURE=0._REAL64,FSCK_COMPARE_FIXED_PRESSURES(2)=0._REAL64
LOGICAL :: FSCK_COMPARE_NN=.FALSE.
CHARACTER(512) :: FSCK_COMPARE_MODEL_FILES(2)=''
CHARACTER(512) :: FSCK_COMPARE_MODEL_NAMES(2)=[CHARACTER(512) :: 'fsck/fsck_model_v1','fsck/fsck_model_v2']
INTEGER :: FSCK_COMPARE_STRIDE=1
REAL(REAL64) :: FSCK_COMPARE_INTERVAL=0._REAL64
CHARACTER(*), PARAMETER :: COMPARE_HEADER= &
   'sample,time_s,mesh,i,j,k,rad_iter,q,g,w,P_Pa,P_NN,xCO2,xH2O,xCO,fv,Tgas_K,Tgas_lookup_K,Tref_K,'// &
   'k_table_m_inverse,k_nn1_m_inverse,k_nn2_m_inverse,k_nn1_raw_m_inverse,k_nn2_raw_m_inverse,'// &
   'rel_error_nn1,rel_error_nn2,rel_error_nn1_raw,rel_error_nn2_raw,P_NN1,P_NN2'
INTEGER :: COMPARE_UNIT=0
LOGICAL :: COMPARE_OPEN=.FALSE.
INTEGER(INT64) :: COMPARE_COUNTER=0_INT64
REAL(REAL64) :: COMPARE_LAST_TIME=-HUGE(1._REAL64),COMPARE_NEXT_TIME=-HUGE(1._REAL64)
CHARACTER(8) :: FSCK_BACKEND='TABLE',FSCK_NN_PRESSURE_UNIT='BAR'
CHARACTER(512) :: FSCK_NN_MODEL_FILE='',FSCK_NN_MODEL_NAME='fsck/fsck_model_v1'
INTEGER :: FSCK_NQUAD=32
CHARACTER(150) :: FSCK_PATH=''
REAL(REAL64) :: FSCK_TREF=300._REAL64 ! Updated from the gas-volume-weighted domain temperature [K]
REAL(REAL64) :: FSCK_PRESSURE_LIMITS(2)=[1._REAL64,2._REAL64] ! bar
REAL(REAL64) :: FSCK_GAS_MAX(3)=[0.25_REAL64,0.25_REAL64,0.1_REAL64]
REAL(REAL64) :: FSCK_SOOT_MAX=1.E-5_REAL64
REAL(REAL64), ALLOCATABLE :: FSCK_G(:),FSCK_W(:)
REAL(REAL64) :: G32(32),W32(32)
LOGICAL :: READY=.FALSE.
#ifdef WITH_ONNX_RUNTIME
TYPE(C_PTR) :: NN_SESSION=C_NULL_PTR,COMPARE_SESSIONS(2)=C_NULL_PTR
INTERFACE
   INTEGER(C_INT) FUNCTION NN_OPEN(PATH,HANDLE,MESSAGE,N) BIND(C,NAME='fds_fsck_onnx_open')
      IMPORT
      CHARACTER(C_CHAR), INTENT(IN) :: PATH(*)
      TYPE(C_PTR), INTENT(OUT) :: HANDLE
      CHARACTER(C_CHAR), INTENT(OUT) :: MESSAGE(*)
      INTEGER(C_INT), VALUE :: N
   END FUNCTION
   INTEGER(C_INT) FUNCTION NN_RUN(HANDLE,X,Y,MESSAGE,N) BIND(C,NAME='fds_fsck_onnx_run')
      IMPORT
      TYPE(C_PTR), VALUE :: HANDLE
      REAL(C_FLOAT), INTENT(IN) :: X(7)
      REAL(C_FLOAT), INTENT(OUT) :: Y(32)
      CHARACTER(C_CHAR), INTENT(OUT) :: MESSAGE(*)
      INTEGER(C_INT), VALUE :: N
   END FUNCTION
   INTEGER(C_INT) FUNCTION NN_RUN_BATCH(HANDLE,X,Y,COUNT,MESSAGE,N) BIND(C,NAME='fds_fsck_onnx_run_batch')
      IMPORT
      TYPE(C_PTR), VALUE :: HANDLE
      INTEGER(C_INT), VALUE :: COUNT,N
      REAL(C_FLOAT), INTENT(IN) :: X(7,*)
      REAL(C_FLOAT), INTENT(OUT) :: Y(32,*)
      CHARACTER(C_CHAR), INTENT(OUT) :: MESSAGE(*)
   END FUNCTION
   INTEGER(C_INT) FUNCTION NN_USES_PAVA(HANDLE) BIND(C,NAME='fds_fsck_onnx_uses_pava')
      IMPORT
      TYPE(C_PTR), VALUE :: HANDLE
   END FUNCTION
END INTERFACE
#endif
CONTAINS
SUBROUTINE FSCK_INIT(ERROR)
CHARACTER(*), INTENT(OUT) :: ERROR
ERROR=''
IF (READY) RETURN
IF (FSCK_NN_BATCH_SIZE<1.OR.FSCK_NN_BATCH_SIZE>65536) THEN
   ERROR='FSCK_NN_BATCH_SIZE must be between 1 and 65536'; RETURN
ENDIF
IF (.NOT.IEEE_IS_FINITE(FSCK_NN_FIXED_PRESSURE).OR.FSCK_NN_FIXED_PRESSURE<0.OR. &
    FSCK_NN_FIXED_PRESSURE>80.OR.(FSCK_NN_FIXED_PRESSURE>0.AND.FSCK_NN_FIXED_PRESSURE<0.1_REAL64).OR. &
    ANY(.NOT.IEEE_IS_FINITE(FSCK_COMPARE_FIXED_PRESSURES)).OR.ANY(FSCK_COMPARE_FIXED_PRESSURES<0).OR. &
    ANY(FSCK_COMPARE_FIXED_PRESSURES>80).OR. &
    ANY(FSCK_COMPARE_FIXED_PRESSURES>0.AND.FSCK_COMPARE_FIXED_PRESSURES<0.1_REAL64)) THEN
   ERROR='FSCK fixed NN pressures must be zero (actual pressure) or 0.1 to 80 bar'; RETURN
ENDIF
IF (.NOT.IEEE_IS_FINITE(FSCK_TABLE_FIXED_PRESSURE).OR.FSCK_TABLE_FIXED_PRESSURE<0.OR. &
    FSCK_TABLE_FIXED_PRESSURE>80.OR. &
    (FSCK_TABLE_FIXED_PRESSURE>0.AND.FSCK_TABLE_FIXED_PRESSURE<0.1_REAL64)) THEN
   ERROR='FSCK_TABLE_FIXED_PRESSURE must be zero (actual pressure) or 0.1 to 80 bar'; RETURN
ENDIF
IF (FSCK_TABLE_FIXED_PRESSURE>0.AND. &
    (FSCK_TABLE_FIXED_PRESSURE<FSCK_PRESSURE_LIMITS(1).OR. &
     FSCK_TABLE_FIXED_PRESSURE>FSCK_PRESSURE_LIMITS(2))) THEN
   ERROR='FSCK_TABLE_FIXED_PRESSURE must be within FSCK_PRESSURE_LIMITS'; RETURN
ENDIF
IF (ALL(FSCK_NQUAD/=[2,4,8,16,32])) THEN
   ERROR='FSCK_NQUAD must be 2, 4, 8, 16, or 32'; RETURN
ENDIF
IF (FSCK_BACKEND/='TABLE'.AND.FSCK_BACKEND/='NN') THEN
   ERROR='FSCK_BACKEND must be TABLE or NN'; RETURN
ENDIF
IF (FSCK_COMPARE_NN) THEN
   IF (FSCK_BACKEND/='TABLE') THEN
      ERROR='FSCK_COMPARE_NN requires FSCK_BACKEND=TABLE'; RETURN
   ENDIF
   IF (FSCK_COMPARE_STRIDE<1.OR..NOT.IEEE_IS_FINITE(FSCK_COMPARE_INTERVAL).OR.FSCK_COMPARE_INTERVAL<0) THEN
      ERROR='FSCK_COMPARE_STRIDE must be positive and FSCK_COMPARE_INTERVAL nonnegative'; RETURN
   ENDIF
ENDIF
IF (FSCK_BACKEND=='NN'.OR.FSCK_COMPARE_NN) THEN
   IF (FSCK_NN_PRESSURE_UNIT/='BAR'.AND.FSCK_NN_PRESSURE_UNIT/='ATM') THEN
      ERROR='FSCK_NN_PRESSURE_UNIT must be BAR or ATM'; RETURN
   ENDIF
   IF (FSCK_BACKEND=='NN') THEN
      CALL INITIALIZE_NN(ERROR)
   ELSE
      CALL INITIALIZE_COMPARE_NN(ERROR)
   ENDIF
   IF (LEN_TRIM(ERROR)>0) RETURN
ENDIF
IF (FSCK_BACKEND=='TABLE'.AND.LEN_TRIM(FSCK_PATH)==0) THEN
   ERROR='FSCK_PATH must name the V4 database directory'; RETURN
ENDIF
IF (.NOT.IEEE_IS_FINITE(FSCK_TREF).OR.FSCK_TREF<300.OR.FSCK_TREF>3000) THEN
   ERROR='FSCK_TREF must be between 300 and 3000 K'; RETURN
ENDIF
IF (ANY(.NOT.IEEE_IS_FINITE(FSCK_PRESSURE_LIMITS)).OR.MINVAL(FSCK_PRESSURE_LIMITS)<0.1_REAL64.OR.&
    MAXVAL(FSCK_PRESSURE_LIMITS)>80.OR.FSCK_PRESSURE_LIMITS(1)>FSCK_PRESSURE_LIMITS(2)) THEN
   ERROR='FSCK_PRESSURE_LIMITS must be ascending, within 0.1 to 80 bar'; RETURN
ENDIF
IF (ANY(.NOT.IEEE_IS_FINITE(FSCK_GAS_MAX)).OR.ANY(FSCK_GAS_MAX<0).OR.&
    ANY(FSCK_GAS_MAX>[1._REAL64,1._REAL64,0.5_REAL64]).OR.&
    .NOT.IEEE_IS_FINITE(FSCK_SOOT_MAX).OR.FSCK_SOOT_MAX<0.OR.FSCK_SOOT_MAX>1.E-5_REAL64) THEN
   ERROR='Invalid FSCK composition bounds'; RETURN
ENDIF
ALLOCATE(FSCK_G(FSCK_NQUAD),FSCK_W(FSCK_NQUAD))
CALL QUADGEN2(.FALSE.,G32,W32,32,2._REAL64)
CALL QUADGEN2(.FALSE.,FSCK_G,FSCK_W,FSCK_NQUAD,2._REAL64)
IF (FSCK_BACKEND=='TABLE') THEN
   V4PATH=TRIM(FSCK_PATH)
   CALL LOADINTOMEM(FSCK_PRESSURE_LIMITS,3000._REAL64,FSCK_GAS_MAX,FSCK_SOOT_MAX,ERROR)
   IF (LEN_TRIM(ERROR)>0) THEN
      DEALLOCATE(FSCK_G,FSCK_W)
      RETURN
   ENDIF
ENDIF
READY=.TRUE.
END SUBROUTINE FSCK_INIT

! STATE = pressure [Pa], xCO2, xH2O, xCO, soot volume fraction, Tgas [K].
! Table data are read-only after initialization; interpolation scratch is local.
SUBROUTINE FSCK_PROPERTIES(STATE,KAPPA,FRACTIONS,ERROR)
REAL(REAL64), INTENT(IN) :: STATE(6)
REAL(REAL64), INTENT(OUT) :: KAPPA(FSCK_NQUAD),FRACTIONS(FSCK_NQUAD)
CHARACTER(*), INTENT(OUT) :: ERROR
TYPE(GASMIXINFO) :: MIX,REF
REAL(REAL64) :: A(FSCK_NQUAD)
KAPPA=0; FRACTIONS=0
CALL CHECK_STATE(STATE,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
IF (FSCK_BACKEND=='NN') THEN
   CALL NN_SPECTRUM(STATE,MAX(300._REAL64,STATE(6)),KAPPA,A,ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
ELSE
   CALL MAKE_MIX(STATE,MIX)
   REF=MIX; REF%T=FSCK_TREF
   CALL FSK_V4_TABLE(MIX,REF,FSCK_NQUAD,KAPPA,A,FSCK_G,G32,W32,32)
ENDIF
! Match V4Table.C and its C wrapper: cm^-1 -> m^-1, including the wrapper floor.
KAPPA=100._REAL64*MAX(KAPPA,1.E-9_REAL64)
FRACTIONS=FSCK_W*A
IF (ANY(.NOT.IEEE_IS_FINITE(KAPPA)).OR.ANY(.NOT.IEEE_IS_FINITE(FRACTIONS)).OR.ANY(FRACTIONS<0)) &
   ERROR='FSCK returned invalid absorption or emission fractions'
END SUBROUTINE FSCK_PROPERTIES

! States and spectra are column-major: each column is one independent local cell.
! Caller bounds COUNT by FSCK_NN_BATCH_SIZE; there is no MPI communication here.
SUBROUTINE FSCK_PROPERTIES_BATCH(COUNT,STATES,KAPPA,FRACTIONS,ERROR)
INTEGER, INTENT(IN) :: COUNT
REAL(REAL64), INTENT(IN) :: STATES(6,COUNT)
REAL(REAL64), INTENT(OUT) :: KAPPA(FSCK_NQUAD,COUNT),FRACTIONS(FSCK_NQUAD,COUNT)
CHARACTER(*), INTENT(OUT) :: ERROR
REAL(REAL64) :: KR(32,COUNT),KS(32,COUNT),TPLANCK(COUNT),A32(32),A(FSCK_NQUAD),GWORK(32)
INTEGER :: C
ERROR=''
IF (COUNT<1.OR.COUNT>FSCK_NN_BATCH_SIZE) THEN
   ERROR='Invalid FSCK NN batch count'; RETURN
ENDIF
DO C=1,COUNT
   CALL CHECK_STATE(STATES(:,C),ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
ENDDO
IF (FSCK_BACKEND/='NN') THEN
   DO C=1,COUNT
      CALL FSCK_PROPERTIES(STATES(:,C),KAPPA(:,C),FRACTIONS(:,C),ERROR)
      IF (LEN_TRIM(ERROR)>0) RETURN
   ENDDO
   RETURN
ENDIF
TPLANCK=FSCK_TREF
CALL NN_DISTRIBUTIONS(COUNT,STATES,TPLANCK,KR,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
TPLANCK=MAX(300._REAL64,STATES(6,:))
IF (ALL(TPLANCK==FSCK_TREF)) THEN
   KS=KR
ELSE
   CALL NN_DISTRIBUTIONS(COUNT,STATES,TPLANCK,KS,ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
   DO C=1,COUNT
      IF (TPLANCK(C)==FSCK_TREF) KS(:,C)=KR(:,C)
   ENDDO
ENDIF
DO C=1,COUNT
   GWORK=G32
   CALL AFUN(G32,KR(:,C),G32,KS(:,C),GWORK,W32,A32)
   CALL K_INTERP(32,G32,KR(:,C),FSCK_NQUAD,FSCK_G,KAPPA(:,C))
   CALL A_INTERP(32,G32,A32,FSCK_NQUAD,FSCK_G,A)
   FRACTIONS(:,C)=FSCK_W*A
ENDDO
KAPPA=100._REAL64*MAX(KAPPA,1.E-9_REAL64)
IF (ANY(.NOT.IEEE_IS_FINITE(KAPPA)).OR.ANY(.NOT.IEEE_IS_FINITE(FRACTIONS)).OR.ANY(FRACTIONS<0)) &
   ERROR='FSCK returned invalid absorption or emission fractions'
END SUBROUTINE FSCK_PROPERTIES_BATCH

SUBROUTINE NN_DISTRIBUTIONS(COUNT,STATES,TPLANCK,K,ERROR)
INTEGER, INTENT(IN) :: COUNT
REAL(REAL64), INTENT(IN) :: STATES(6,COUNT),TPLANCK(COUNT)
REAL(REAL64), INTENT(OUT) :: K(32,COUNT)
CHARACTER(*), INTENT(OUT) :: ERROR
#ifdef WITH_ONNX_RUNTIME
REAL(C_FLOAT) :: X(7,COUNT),Y(32,COUNT)
CHARACTER(C_CHAR) :: MESSAGE(1024)
INTEGER(C_INT) :: STATUS
INTEGER :: C
INTEGER(INT64) :: TIMER_TICK
DO C=1,COUNT
   X(:,C)=REAL([NN_INPUT_PRESSURE(STATES(1,C),FSCK_NN_FIXED_PRESSURE),STATES(2:5,C), &
                MAX(300._REAL64,STATES(6,C)),TPLANCK(C)],C_FLOAT)
ENDDO
MESSAGE=C_NULL_CHAR
CALL FSCK_TIMER_START(TIMER_TICK)
STATUS=NN_RUN_BATCH(NN_SESSION,X,Y,INT(COUNT,C_INT),MESSAGE,1024_C_INT)
CALL FSCK_TIMER_STOP(FSCK_TIMER_NN,TIMER_TICK,COUNT)
CALL NN_ERROR(STATUS,MESSAGE,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
IF (ANY(.NOT.IEEE_IS_FINITE(Y)).OR.ANY(REAL(Y,REAL64)>LOG(HUGE(1._REAL64)))) THEN
   ERROR='FSCK NN returned invalid ln(kappa)'; RETURN
ENDIF
K=EXP(MAX(REAL(Y,REAL64),LOG(TINY(1._REAL64))))
DO C=1,COUNT
   CALL REPAIR_NN_KAPPA(NN_SESSION,K(:,C))
ENDDO
#else
K=0; ERROR='FSCK NN requires ONNX Runtime support; rebuild with ONNXRUNTIME_HOME'
#endif
END SUBROUTINE NN_DISTRIBUTIONS

! Planck fractions for a boundary source in the adjacent gas's reference coordinate.
SUBROUTINE FSCK_EMISSION_FRACTIONS(STATE,TSOURCE,FRACTIONS,ERROR)
REAL(REAL64), INTENT(IN) :: STATE(6),TSOURCE
REAL(REAL64), INTENT(OUT) :: FRACTIONS(FSCK_NQUAD)
CHARACTER(*), INTENT(OUT) :: ERROR
TYPE(GASMIXINFO) :: MIX
REAL(REAL64) :: KR(32),KS(32),DUMMY(32),A32(32),A(FSCK_NQUAD),GWORK(32),K_UNUSED(FSCK_NQUAD)
FRACTIONS=0
CALL CHECK_STATE(STATE,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
IF (.NOT.IEEE_IS_FINITE(TSOURCE).OR.TSOURCE>3000.OR.TSOURCE<=0) THEN
   ERROR='FSCK source temperature must be positive and at most 3000 K'; RETURN
ENDIF
IF (FSCK_BACKEND=='NN') THEN
   CALL NN_SPECTRUM(STATE,MAX(300._REAL64,TSOURCE),K_UNUSED,A,ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
ELSE
CALL MAKE_MIX(STATE,MIX)
CALL GET_KA(MIX,FSCK_TREF,G32,W32,KR,DUMMY)
CALL GET_KA(MIX,MAX(300._REAL64,TSOURCE),G32,W32,KS,DUMMY)
GWORK=G32
CALL AFUN(G32,KR,G32,KS,GWORK,W32,A32)
CALL A_INTERP(32,G32,A32,FSCK_NQUAD,FSCK_G,A)
ENDIF
FRACTIONS=FSCK_W*A
IF (ANY(.NOT.IEEE_IS_FINITE(FRACTIONS)).OR.ANY(FRACTIONS<0)) ERROR='Invalid FSCK boundary fractions'
END SUBROUTINE FSCK_EMISSION_FRACTIONS

! One independent adjacent-gas state and source temperature per boundary face.
SUBROUTINE FSCK_EMISSION_FRACTIONS_BATCH(COUNT,STATES,TSOURCE,FRACTIONS,ERROR)
INTEGER, INTENT(IN) :: COUNT
REAL(REAL64), INTENT(IN) :: STATES(6,COUNT),TSOURCE(COUNT)
REAL(REAL64), INTENT(OUT) :: FRACTIONS(FSCK_NQUAD,COUNT)
CHARACTER(*), INTENT(OUT) :: ERROR
REAL(REAL64) :: KR(32,COUNT),KS(32,COUNT),TPLANCK(COUNT),A32(32),A(FSCK_NQUAD),GWORK(32)
INTEGER :: C
ERROR=''; FRACTIONS=0
IF (COUNT<1.OR.COUNT>FSCK_NN_BATCH_SIZE) THEN
   ERROR='Invalid FSCK boundary batch count'; RETURN
ENDIF
DO C=1,COUNT
   CALL CHECK_STATE(STATES(:,C),ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
ENDDO
IF (ANY(.NOT.IEEE_IS_FINITE(TSOURCE)).OR.ANY(TSOURCE>3000).OR.ANY(TSOURCE<=0)) THEN
   ERROR='FSCK source temperature must be positive and at most 3000 K'; RETURN
ENDIF
IF (FSCK_BACKEND/='NN'.OR.FSCK_NN_BATCH_SIZE==1) THEN
   DO C=1,COUNT
      CALL FSCK_EMISSION_FRACTIONS(STATES(:,C),TSOURCE(C),FRACTIONS(:,C),ERROR)
      IF (LEN_TRIM(ERROR)>0) RETURN
   ENDDO
   RETURN
ENDIF
TPLANCK=FSCK_TREF
CALL NN_DISTRIBUTIONS(COUNT,STATES,TPLANCK,KR,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
TPLANCK=MAX(300._REAL64,TSOURCE)
IF (ALL(TPLANCK==FSCK_TREF)) THEN
   KS=KR
ELSE
   CALL NN_DISTRIBUTIONS(COUNT,STATES,TPLANCK,KS,ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
   DO C=1,COUNT
      IF (TPLANCK(C)==FSCK_TREF) KS(:,C)=KR(:,C)
   ENDDO
ENDIF
DO C=1,COUNT
   GWORK=G32
   CALL AFUN(G32,KR(:,C),G32,KS(:,C),GWORK,W32,A32)
   CALL A_INTERP(32,G32,A32,FSCK_NQUAD,FSCK_G,A)
   FRACTIONS(:,C)=FSCK_W*A
   IF (ANY(.NOT.IEEE_IS_FINITE(FRACTIONS(:,C))).OR.ANY(FRACTIONS(:,C)<0)) THEN
      WRITE(ERROR,'(A,I0,A,L1)') 'Invalid FSCK boundary fractions: batch face=',C, &
         ', running_max=',FSCK_NN_RUNNING_MAX
      WRITE(ERROR_UNIT,'(A,A)') 'FSCK diagnostic: ',TRIM(ERROR)
      WRITE(ERROR_UNIT,'(A,6ES24.16)') 'P_Pa,xCO2,xH2O,xCO,fv,Tgas_K: ',STATES(:,C)
      WRITE(ERROR_UNIT,'(A,2ES24.16)') 'Tref_K,Tsource_K: ',FSCK_TREF,TSOURCE(C)
      WRITE(ERROR_UNIT,'(A,L1,A,L1)') 'KR monotone: ',ALL(KR(2:32,C)>=KR(1:31,C)), &
         ', KS monotone: ',ALL(KS(2:32,C)>=KS(1:31,C))
      WRITE(ERROR_UNIT,'(A,32ES24.16)') 'KR_cm_inverse: ',KR(:,C)
      WRITE(ERROR_UNIT,'(A,32ES24.16)') 'KS_cm_inverse: ',KS(:,C)
      WRITE(ERROR_UNIT,'(A,32ES24.16)') 'A32: ',A32
      WRITE(ERROR_UNIT,'(A,*(ES24.16))') 'fractions: ',FRACTIONS(:,C)
      FLUSH(ERROR_UNIT)
      RETURN
   ENDIF
ENDDO
IF (ANY(.NOT.IEEE_IS_FINITE(FRACTIONS)).OR.ANY(FRACTIONS<0)) ERROR='Invalid FSCK boundary fractions'
END SUBROUTINE FSCK_EMISSION_FRACTIONS_BATCH

SUBROUTINE CHECK_STATE(STATE,ERROR)
REAL(REAL64), INTENT(IN) :: STATE(6)
CHARACTER(*), INTENT(OUT) :: ERROR
REAL(REAL64) :: PB
ERROR=''
IF (.NOT.READY) THEN
   ERROR='FSCK database is not initialized'; RETURN
ENDIF
IF (ANY(.NOT.IEEE_IS_FINITE(STATE))) THEN
   ERROR='Nonfinite FSCK state'; RETURN
ENDIF
PB=STATE(1)/1.E5_REAL64
IF (FSCK_BACKEND=='TABLE'.AND.FSCK_TABLE_FIXED_PRESSURE>0) PB=FSCK_TABLE_FIXED_PRESSURE
IF (PB<FSCK_PRESSURE_LIMITS(1)-1.E-8_REAL64.OR.PB>FSCK_PRESSURE_LIMITS(2)+1.E-8_REAL64) THEN
   ERROR='Pressure outside FSCK_PRESSURE_LIMITS (bar)'; RETURN
ENDIF
IF (ANY(STATE(2:4)<0).OR.ANY(STATE(2:4)>FSCK_GAS_MAX+1.E-12_REAL64).OR.&
    STATE(5)<0.OR.STATE(5)>FSCK_SOOT_MAX+1.E-15_REAL64) THEN
   ERROR='Composition outside FSCK_GAS_MAX or FSCK_SOOT_MAX'; RETURN
ENDIF
IF (STATE(6)<=0.OR.STATE(6)>3000) ERROR='FSCK gas temperature must be positive and at most 3000 K'
END SUBROUTINE CHECK_STATE
SUBROUTINE MAKE_MIX(STATE,MIX)
REAL(REAL64), INTENT(IN) :: STATE(6)
TYPE(GASMIXINFO), INTENT(OUT) :: MIX
MIX%P=STATE(1)/1.E5_REAL64
IF (FSCK_TABLE_FIXED_PRESSURE>0) MIX%P=FSCK_TABLE_FIXED_PRESSURE
MIX%XCO2=STATE(2); MIX%XH2O=STATE(3); MIX%XCO=STATE(4)
MIX%FV=STATE(5); MIX%T=MAX(300._REAL64,STATE(6))
MIX%XCH4=0; MIX%XC2H4=0
END SUBROUTINE MAKE_MIX

! An explicit file overrides the default embedded name, preserving existing inputs.
FUNCTION MODEL_ID(NAME,FILE) RESULT(ID)
CHARACTER(*), INTENT(IN) :: NAME,FILE
CHARACTER(512) :: ID
ID=NAME
IF (LEN_TRIM(FILE)>0) ID=FILE
END FUNCTION MODEL_ID

SUBROUTINE INITIALIZE_NN(ERROR)
CHARACTER(*), INTENT(OUT) :: ERROR
#ifdef WITH_ONNX_RUNTIME
CHARACTER(C_CHAR) :: MESSAGE(1024)
INTEGER(C_INT) :: STATUS
IF (C_ASSOCIATED(NN_SESSION)) THEN
   ERROR=''; RETURN
ENDIF
MESSAGE=C_NULL_CHAR
STATUS=NN_OPEN(TRIM(MODEL_ID(FSCK_NN_MODEL_NAME,FSCK_NN_MODEL_FILE))//C_NULL_CHAR,NN_SESSION,MESSAGE,1024_C_INT)
CALL NN_ERROR(STATUS,MESSAGE,ERROR)
#else
ERROR='FSCK NN requires ONNX Runtime support; rebuild with ONNXRUNTIME_HOME'
#endif
END SUBROUTINE INITIALIZE_NN

#ifdef WITH_ONNX_RUNTIME
SUBROUTINE NN_ERROR(STATUS,MESSAGE,ERROR)
INTEGER(C_INT), INTENT(IN) :: STATUS
CHARACTER(C_CHAR), INTENT(IN) :: MESSAGE(:)
CHARACTER(*), INTENT(OUT) :: ERROR
INTEGER :: I
ERROR=''
IF (STATUS==0) RETURN
DO I=1,MIN(SIZE(MESSAGE),LEN(ERROR))
   IF (MESSAGE(I)==C_NULL_CHAR) EXIT
   ERROR(I:I)=MESSAGE(I)
ENDDO
END SUBROUTINE NN_ERROR
#endif

! Infer a distribution in native database units (cm^-1). The model already
! includes preprocessing and emits ln(k). NN3 alone applies PAVA before afun.
! Convert only the NN input; the physical STATE and TABLE lookup are unchanged.
REAL(REAL64) FUNCTION NN_INPUT_PRESSURE(P_PA,FIXED_BAR) RESULT(P_INPUT)
REAL(REAL64), INTENT(IN) :: P_PA,FIXED_BAR
REAL(REAL64) :: PRESSURE_PA,SCALE
PRESSURE_PA=P_PA
IF (FIXED_BAR>0) PRESSURE_PA=FIXED_BAR*1.E5_REAL64
SCALE=1.E5_REAL64
IF (FSCK_NN_PRESSURE_UNIT=='ATM') SCALE=101325._REAL64
P_INPUT=PRESSURE_PA/SCALE
END FUNCTION NN_INPUT_PRESSURE

SUBROUTINE NN_DISTRIBUTION(STATE,TPLANCK,K,ERROR,SESSION,K_RAW,FIXED_PRESSURE)
REAL(REAL64), INTENT(IN) :: STATE(6),TPLANCK
REAL(REAL64), INTENT(OUT) :: K(32)
CHARACTER(*), INTENT(OUT) :: ERROR
TYPE(C_PTR), OPTIONAL, INTENT(IN) :: SESSION
REAL(REAL64), OPTIONAL, INTENT(OUT) :: K_RAW(32)
REAL(REAL64), OPTIONAL, INTENT(IN) :: FIXED_PRESSURE
#ifdef WITH_ONNX_RUNTIME
REAL(C_FLOAT) :: X(7),Y(32)
REAL(REAL64) :: FIXED_BAR
CHARACTER(C_CHAR) :: MESSAGE(1024)
INTEGER(C_INT) :: STATUS
INTEGER(INT64) :: TIMER_TICK
FIXED_BAR=FSCK_NN_FIXED_PRESSURE
IF (PRESENT(FIXED_PRESSURE)) FIXED_BAR=FIXED_PRESSURE
X=REAL([NN_INPUT_PRESSURE(STATE(1),FIXED_BAR),STATE(2:5),MAX(300._REAL64,STATE(6)),TPLANCK],C_FLOAT)
MESSAGE=C_NULL_CHAR
CALL FSCK_TIMER_START(TIMER_TICK)
IF (PRESENT(SESSION)) THEN
   STATUS=NN_RUN(SESSION,X,Y,MESSAGE,1024_C_INT)
ELSE
   STATUS=NN_RUN(NN_SESSION,X,Y,MESSAGE,1024_C_INT)
ENDIF
CALL FSCK_TIMER_STOP(FSCK_TIMER_NN,TIMER_TICK,1)
CALL NN_ERROR(STATUS,MESSAGE,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
IF (ANY(.NOT.IEEE_IS_FINITE(Y)).OR.ANY(REAL(Y,REAL64)>LOG(HUGE(1._REAL64)))) THEN
   ERROR='FSCK NN returned invalid ln(kappa)'; RETURN
ENDIF
K=EXP(MAX(REAL(Y,REAL64),LOG(TINY(1._REAL64))))
IF (PRESENT(K_RAW)) K_RAW=K
IF (PRESENT(SESSION)) THEN
   CALL REPAIR_NN_KAPPA(SESSION,K)
ELSE
   CALL REPAIR_NN_KAPPA(NN_SESSION,K)
ENDIF
#else
K=0; ERROR='FSCK NN requires ONNX Runtime support; rebuild with ONNXRUNTIME_HOME'
#endif
END SUBROUTINE NN_DISTRIBUTION

! Model-specific correction in native kappa units, before quadrature resampling.
! Apply the same policy to scalar, batched, boundary and comparison sessions.
#ifdef WITH_ONNX_RUNTIME
SUBROUTINE REPAIR_NN_KAPPA(SESSION,K)
TYPE(C_PTR), INTENT(IN) :: SESSION
REAL(REAL64), INTENT(INOUT) :: K(32)
INTEGER :: Q
IF (NN_USES_PAVA(SESSION)==1_C_INT) THEN
   CALL PAVA_MONOTONE(K,32)
ELSEIF (FSCK_NN_RUNNING_MAX) THEN
   DO Q=2,32
      K(Q)=MAX(K(Q),K(Q-1))
   ENDDO
ENDIF
END SUBROUTINE REPAIR_NN_KAPPA
#endif

! NN3 projects the unconstrained NN1 kappa onto a nondecreasing sequence.
subroutine pava_monotone(y, n)
  ! In-place isotonic regression (PAVA): projects y(1:n) onto the nearest
  ! (least-squares) non-decreasing sequence. Single forward pass with
  ! backward merging -- O(n). n is small and fixed (32), so plain
  ! automatic arrays are used; no allocation needed.
  use iso_fortran_env, only: real64
  implicit none
  integer,      intent(in)    :: n
  real(real64), intent(inout) :: y(n)

  real(real64) :: block_mean(n)
  integer      :: block_cnt(n)
  integer      :: top, i, b, pos, cnt
  real(real64) :: mean

  top = 0   ! number of blocks currently on the stack (0 = empty)

  do i = 1, n
     mean = y(i)
     cnt  = 1
     do while (top > 0)
        if (block_mean(top) <= mean) exit       ! no violation, stop merging
        mean = (mean*cnt + block_mean(top)*block_cnt(top)) &
               / real(cnt + block_cnt(top), real64)
        cnt  = cnt + block_cnt(top)
        top  = top - 1
     end do
     top = top + 1
     block_mean(top) = mean
     block_cnt(top)  = cnt
  end do

  ! expand blocks back into y, in place
  pos = 0
  do b = 1, top
     y(pos+1 : pos+block_cnt(b)) = block_mean(b)
     pos = pos + block_cnt(b)
  end do
end subroutine pava_monotone

SUBROUTINE NN_SPECTRUM(STATE,TSOURCE,K,A,ERROR)
REAL(REAL64), INTENT(IN) :: STATE(6),TSOURCE
REAL(REAL64), INTENT(OUT) :: K(FSCK_NQUAD),A(FSCK_NQUAD)
CHARACTER(*), INTENT(OUT) :: ERROR
REAL(REAL64) :: KR(32),KS(32),A32(32),GWORK(32)
CALL NN_DISTRIBUTION(STATE,FSCK_TREF,KR,ERROR)
IF (LEN_TRIM(ERROR)>0) RETURN
IF (TSOURCE==FSCK_TREF) THEN
   KS=KR
ELSE
   CALL NN_DISTRIBUTION(STATE,TSOURCE,KS,ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
ENDIF
GWORK=G32
CALL AFUN(G32,KR,G32,KS,GWORK,W32,A32)
CALL K_INTERP(32,G32,KR,FSCK_NQUAD,FSCK_G,K)
CALL A_INTERP(32,G32,A32,FSCK_NQUAD,FSCK_G,A)
END SUBROUTINE NN_SPECTRUM


! Comparison sessions are independent of the selected radiation backend.
SUBROUTINE INITIALIZE_COMPARE_NN(ERROR)
CHARACTER(*), INTENT(OUT) :: ERROR
#ifdef WITH_ONNX_RUNTIME
CHARACTER(C_CHAR) :: MESSAGE(1024)
INTEGER(C_INT) :: STATUS
INTEGER :: M
ERROR=''
DO M=1,2
   IF (C_ASSOCIATED(COMPARE_SESSIONS(M))) CYCLE
   MESSAGE=C_NULL_CHAR
   STATUS=NN_OPEN(TRIM(MODEL_ID(FSCK_COMPARE_MODEL_NAMES(M),FSCK_COMPARE_MODEL_FILES(M)))//C_NULL_CHAR, &
                  COMPARE_SESSIONS(M),MESSAGE,1024_C_INT)
   CALL NN_ERROR(STATUS,MESSAGE,ERROR)
   IF (LEN_TRIM(ERROR)>0) RETURN
ENDDO
#else
ERROR='FSCK_COMPARE_NN requires ONNX Runtime support; rebuild with ONNXRUNTIME_HOME'
#endif
END SUBROUTINE INITIALIZE_COMPARE_NN

SUBROUTINE FSCK_COMPARE_START(PREFIX,RANK,APPEND,ERROR)
CHARACTER(*), INTENT(IN) :: PREFIX
INTEGER, INTENT(IN) :: RANK
LOGICAL, INTENT(IN) :: APPEND
CHARACTER(*), INTENT(OUT) :: ERROR
CHARACTER(1024) :: FILENAME,EXISTING_HEADER
CHARACTER(32) :: RANK_TEXT
INTEGER :: IOS,META_UNIT
LOGICAL :: EXISTS,WRITE_HEADER
ERROR=''
IF (.NOT.FSCK_COMPARE_NN.OR.COMPARE_OPEN) RETURN
WRITE(RANK_TEXT,'(I0)') RANK
FILENAME=TRIM(PREFIX)//'_fsck_compare_rank'//TRIM(RANK_TEXT)//'.csv'
INQUIRE(FILE=TRIM(FILENAME),EXIST=EXISTS)
WRITE_HEADER=.NOT.(APPEND.AND.EXISTS)
IF (.NOT.WRITE_HEADER) THEN
   OPEN(NEWUNIT=META_UNIT,FILE=TRIM(FILENAME),STATUS='OLD',ACTION='READ',IOSTAT=IOS,IOMSG=ERROR)
   IF (IOS/=0) RETURN
   READ(META_UNIT,'(A)',IOSTAT=IOS,IOMSG=ERROR) EXISTING_HEADER
   CLOSE(META_UNIT)
   IF (IOS/=0) RETURN
   IF (TRIM(EXISTING_HEADER)/=COMPARE_HEADER) THEN
      ERROR='FSCK comparison CSV uses an older schema; use a new output directory or CHID'; RETURN
   ENDIF
ENDIF
IF (WRITE_HEADER) THEN
   OPEN(NEWUNIT=COMPARE_UNIT,FILE=TRIM(FILENAME),STATUS='REPLACE',ACTION='WRITE',IOSTAT=IOS,IOMSG=ERROR)
ELSE
   OPEN(NEWUNIT=COMPARE_UNIT,FILE=TRIM(FILENAME),STATUS='OLD',POSITION='APPEND',ACTION='WRITE',IOSTAT=IOS,IOMSG=ERROR)
ENDIF
IF (IOS/=0) RETURN
COMPARE_OPEN=.TRUE.
IF (WRITE_HEADER) THEN
   WRITE(COMPARE_UNIT,'(A)',IOSTAT=IOS,IOMSG=ERROR) COMPARE_HEADER
   IF (IOS/=0) RETURN
ENDIF
! Sidecar records the model identity and sampling settings without disrupting CSV readers.
OPEN(NEWUNIT=META_UNIT,FILE=TRIM(FILENAME)//'.meta',STATUS='REPLACE',ACTION='WRITE',IOSTAT=IOS,IOMSG=ERROR)
IF (IOS/=0) RETURN
WRITE(META_UNIT,'(A)',IOSTAT=IOS,IOMSG=ERROR) 'NN1='//TRIM(MODEL_ID(FSCK_COMPARE_MODEL_NAMES(1),FSCK_COMPARE_MODEL_FILES(1))), &
   'NN2='//TRIM(MODEL_ID(FSCK_COMPARE_MODEL_NAMES(2),FSCK_COMPARE_MODEL_FILES(2))), &
   'NN_PRESSURE_UNIT='//TRIM(FSCK_NN_PRESSURE_UNIT)
IF (IOS==0) WRITE(META_UNIT,'(A,ES24.16)',IOSTAT=IOS,IOMSG=ERROR) &
   'NN1_FIXED_PRESSURE_BAR=',FSCK_COMPARE_FIXED_PRESSURES(1),'NN2_FIXED_PRESSURE_BAR=',FSCK_COMPARE_FIXED_PRESSURES(2)
IF (IOS==0) WRITE(META_UNIT,'(A,ES24.16)',IOSTAT=IOS,IOMSG=ERROR) &
   'TABLE_FIXED_PRESSURE_BAR=',FSCK_TABLE_FIXED_PRESSURE
IF (IOS==0) WRITE(META_UNIT,'(A,I0)',IOSTAT=IOS,IOMSG=ERROR) 'NQUAD=',FSCK_NQUAD, &
   'CELL_STRIDE=',FSCK_COMPARE_STRIDE
IF (IOS==0) WRITE(META_UNIT,'(A,ES24.16)',IOSTAT=IOS,IOMSG=ERROR) 'INTERVAL_S=',FSCK_COMPARE_INTERVAL
CLOSE(META_UNIT)
IF (IOS==0) ERROR=''
END SUBROUTINE FSCK_COMPARE_START

! The table kappa is INTENT(IN). This diagnostic cannot replace radiation properties.
! Sampling is per rank, across meshes, and only on the first radiation iteration.
SUBROUTINE FSCK_COMPARE_RECORD(STATE,K_TABLE,TIME,NM,I,J,K,RAD_ITER,ERROR)
REAL(REAL64), INTENT(IN) :: STATE(6),K_TABLE(FSCK_NQUAD),TIME
INTEGER, INTENT(IN) :: NM,I,J,K,RAD_ITER
CHARACTER(*), INTENT(OUT) :: ERROR
#ifdef WITH_ONNX_RUNTIME
REAL(REAL64) :: DISTRIBUTION(32),RAW(32),K_NN(FSCK_NQUAD,2),K_RAW(FSCK_NQUAD,2),DENOM,P_NN,P_MODELS(2)
INTEGER :: M,Q,IOS
#endif
ERROR=''
IF (.NOT.FSCK_COMPARE_NN) RETURN
IF (FSCK_BACKEND/='TABLE'.OR..NOT.COMPARE_OPEN) THEN
   ERROR='FSCK comparison output is not initialized for TABLE mode'; RETURN
ENDIF
IF (RAD_ITER/=1) RETURN
IF (ABS(TIME-COMPARE_LAST_TIME)>1.E-12_REAL64) THEN
   IF (TIME<COMPARE_NEXT_TIME-1.E-12_REAL64) RETURN
   COMPARE_LAST_TIME=TIME
   COMPARE_NEXT_TIME=TIME+FSCK_COMPARE_INTERVAL
ENDIF
COMPARE_COUNTER=COMPARE_COUNTER+1_INT64
IF (MOD(COMPARE_COUNTER-1_INT64,INT(FSCK_COMPARE_STRIDE,INT64))/=0_INT64) RETURN
#ifdef WITH_ONNX_RUNTIME
DO M=1,2
   CALL NN_DISTRIBUTION(STATE,FSCK_TREF,DISTRIBUTION,ERROR,SESSION=COMPARE_SESSIONS(M),K_RAW=RAW, &
                        FIXED_PRESSURE=FSCK_COMPARE_FIXED_PRESSURES(M))
   P_MODELS(M)=NN_INPUT_PRESSURE(STATE(1),FSCK_COMPARE_FIXED_PRESSURES(M))
   IF (LEN_TRIM(ERROR)>0) RETURN
   CALL K_INTERP(32,G32,DISTRIBUTION,FSCK_NQUAD,FSCK_G,K_NN(:,M))
   CALL K_INTERP(32,G32,RAW,FSCK_NQUAD,FSCK_G,K_RAW(:,M))
ENDDO
K_NN=100._REAL64*MAX(K_NN,1.E-9_REAL64)
K_RAW=100._REAL64*MAX(K_RAW,1.E-9_REAL64)
IF (ANY(.NOT.IEEE_IS_FINITE(K_NN)).OR.ANY(.NOT.IEEE_IS_FINITE(K_RAW))) THEN
   ERROR='Invalid FSCK comparison predictions'; RETURN
ENDIF
P_NN=NN_INPUT_PRESSURE(STATE(1),0._REAL64) ! Legacy column: actual pressure in NN units.
DO Q=1,FSCK_NQUAD
   DENOM=MAX(ABS(K_TABLE(Q)),1.E-7_REAL64)
   WRITE(COMPARE_UNIT,'(I0,A,ES24.16,6(A,I0),*(A,ES24.16))',IOSTAT=IOS,IOMSG=ERROR) &
      COMPARE_COUNTER,',',TIME,',',NM,',',I,',',J,',',K,',',RAD_ITER,',',Q, &
      ',',FSCK_G(Q),',',FSCK_W(Q),',',STATE(1),',',P_NN,',',STATE(2),',',STATE(3),',',STATE(4),',',STATE(5), &
      ',',STATE(6),',',MAX(300._REAL64,STATE(6)),',',FSCK_TREF,',',K_TABLE(Q), &
      ',',K_NN(Q,1),',',K_NN(Q,2),',',K_RAW(Q,1),',',K_RAW(Q,2), &
      ',',ABS(K_NN(Q,1)-K_TABLE(Q))/DENOM,',',ABS(K_NN(Q,2)-K_TABLE(Q))/DENOM, &
      ',',ABS(K_RAW(Q,1)-K_TABLE(Q))/DENOM,',',ABS(K_RAW(Q,2)-K_TABLE(Q))/DENOM,',',P_MODELS(1),',',P_MODELS(2)
   IF (IOS/=0) RETURN
ENDDO
FLUSH(COMPARE_UNIT,IOSTAT=IOS,IOMSG=ERROR)
IF (IOS==0) ERROR=''
#else
ERROR='FSCK_COMPARE_NN requires ONNX Runtime support; rebuild with ONNXRUNTIME_HOME'
#endif
END SUBROUTINE FSCK_COMPARE_RECORD

END MODULE FSCK_DATABASE
