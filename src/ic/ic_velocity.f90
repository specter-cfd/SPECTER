! =====================================================================
! NAME       : ic_velocity.f90
! DESCRIPTION: Initial conditions for all VelocityBase solver classes.
!              These initial conditions can be used to initialize
!              velocities in other solver classes, using composition of
!              initial condition operators, as long as no correlation
!              between the fields is needed.
!
! Initial conditions avaliable:
!   read_v       : Reads velocity from an input file numbered by stat
!   null_v       : Null velocity field
!   cbnoise_v    : Incompressible noise that satisfies no-slip at the
!                  walls (Clever & Busse)
!   couette_v    : Adds the laminar Couette profile to vx and vy, with
!                  the wall velocities of &velbound
!   poiseuille_v : Adds the laminar Poiseuille profile to vx and vy
!
! SPECTER version of GHOST's ic_velocity.f90 (new_paradigm branch).
! cbnoise_v is the noise of examples/initialv.f90 of SPECTER
! (M. Fontana).
!
! DATE       : 01/16/26 (PDM)
! =====================================================================

module ic_velocity
  USE icbase_mod

  IMPLICIT NONE

  ! ================= Initial conditions supported ====================
  type, extends(icBase) :: icRead_v
    contains
      procedure :: init_GState => init_readv
  end type icRead_v
  type, extends(icBase) :: icNull_v
    contains
      procedure :: init_GState => init_nullv
  end type icNull_v
  type, extends(icBase) :: icCbnoise_v
    contains
      procedure :: init_GState => init_cbnoisev
  end type icCbnoise_v
  type, extends(icBase) :: icCouette_v
    contains
      procedure :: init_GState => init_couettev
  end type icCouette_v
  type, extends(icBase) :: icPoiseuille_v
    contains
      procedure :: init_GState => init_poiseuillev
  end type icPoiseuille_v
! type, extends(icBase) :: icUserdef_v
!   contains
!     procedure :: init_GState => init_userdefv
! end type icUserdef_v

CONTAINS

  ! ===================================================================
  ! Initial conditions
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Read the velocity field from restart files
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_readv(this,solver,state)
    use gstate_mod
    use hd_mod
    use iovar
    use status
    use filefmt
    use fft
    use commtypes
    implicit none

    class    (icRead_v), intent   (in)          :: this
    class(EquationBase), intent(inout)          :: solver
    type   (GStateComp), intent(inout)          :: state(:)
    real   (kind=GP), pointer, dimension(:,:,:) :: R1
    integer                                     :: i
    logical                                     :: bret

    if ((stat .eq. 0).and.(solver%myrank_ .eq. 0)) then
      stop 'Cannot read files if starting a new run with stat=0'
    endif
    call solver%workspace_%get_real_tmp(R1,bret)
    select type (solver)
    class is (VelocityBase)
      tind = int(stat)
      WRITE(ext, fmtext) tind
      do i = solver%VELOCITY,solver%VELOCITY+solver%nc_-1
        call io_read(1,solver%idir_,trim(solver%sstate_(i)),ext,solver%planio_,R1)
        call fftp3d_real_to_complex(planfc,R1,state(i)%ccomp,MPI_COMM_WORLD)
      end do
    class default
      error stop "This solver does not support velocity field ICs"
    end select
    call solver%workspace_%free_real_tmp(R1)
  end subroutine init_readv


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Null velocity
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_nullv(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use mpivars
    implicit none

    class    (icNull_v), intent   (in) :: this
    class(EquationBase), intent(inout) :: solver
    type   (GStateComp), intent(inout) :: state(:)
    integer                            :: i,j,k

    select type (solver)
    class is (VelocityBase)
!$omp parallel do collapse(2) private (k)
      DO i = ista,iend
         DO j = 1,ny
            DO CONCURRENT (k=1:nz)
              state(solver%VELOCITY  )%ccomp(k,j,i) = 0.0_GP
              state(solver%VELOCITY+1)%ccomp(k,j,i) = 0.0_GP
              state(solver%VELOCITY+2)%ccomp(k,j,i) = 0.0_GP
            END DO
         END DO
      END DO
    class default
      error stop "This solver does not support velocity field ICs"
    end select
  end subroutine init_nullv


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! 3D BC-satisfying, incompressible noise
  !! From Clever & Busse "Tertiary and quaternary solutions for
  !! plane Couette flow". C1 = dPhi/dz, C2 = Phi, C3 = Psi
  !! For amplitude decay, remember that is Phi~k^-3 => v_phi~k^-1
  !! and Psi~k^-2 => v_psi~k^-1.
  !! Derivatives in z direction are calculated analytically, to
  !! have a more accurate initial condition (specially the no-slip)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !   u0    : energy of the velocity, <|v|^2> (see normvec)
  !   kdn   : minimum perpendicular wave number
  !   kup   : maximum perpendicular wave number
  !   nmin  : minimum Chandrasekhar-Reid harmonic
  !   nmax  : maximum Chandrasekhar-Reid harmonic
  !   rphase: random phase of Psi (.true.) or tied to the phase
  !           of Phi (.false., default)
  subroutine init_cbnoisev(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use boxsize
    use kes
    use var
    use status
    use random
    use fft
    use mpivars
    use commtypes
    implicit none

    class (icCbnoise_v), intent   (in)          :: this
    class(EquationBase), intent(inout)          :: solver
    type   (GStateComp), intent(inout)          :: state(:)
    complex(kind=GP), pointer, dimension(:,:,:) :: C1,C2,C3,C4,C5,C6
    real   (kind=GP)                            :: u0,kdn,kup
    real   (kind=GP)                            :: rm1,rmp,rmq
    real   (kind=GP)                            :: rcr(8)
    integer                                     :: nmin,nmax
    logical                                     :: rphase
    integer                                     :: i,j,k,kk
    logical                                     :: bret

    namelist/ cbnoise_v / u0,kdn,kup,nmin,nmax,rphase
    call solver%workspace_%get_complex_tmp(C1,bret)
    call solver%workspace_%get_complex_tmp(C2,bret)
    call solver%workspace_%get_complex_tmp(C3,bret)
    call solver%workspace_%get_complex_tmp(C4,bret)
    call solver%workspace_%get_complex_tmp(C5,bret)
    call solver%workspace_%get_complex_tmp(C6,bret)
    select type (solver)
    class is (VelocityBase)
    ! Read parameters from a namelist in the input file
    rphase = .false.
    if ( myrank .eq. 0 ) then
      open(1,file=solver%infile_,status='unknown',form="formatted")
      read(1,NML=cbnoise_v)
      close(1)
    endif
    call mpi_bcast(u0    ,1,GC_REAL    ,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(kdn   ,1,GC_REAL    ,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(kup   ,1,GC_REAL    ,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(nmin  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(nmax  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(rphase,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)

    ! CR "wavenumbers"
    rcr = (/  4.73004074,  7.85320462, 10.99560784, 14.13716549, &
             17.27875966, 20.42035225, 23.56194490, 26.70353756 /)

    C1 = 0; C2 = 0; C3 = 0
    DO kk = nmin,nmax
    IF ( kk .le. 8 ) THEN
       rm1 = rcr(kk)
    ELSE IF ( MODULO(kk, 2) .eq. 1 ) THEN
       rm1 = (2*kk - 0.5)*pi
    ELSE
       rm1 = (2*kk + 0.5)*pi
    ENDIF

    IF (ista.eq.1) THEN
       DO j = 2,ny/2+1
          IF ((kk2(1,j,1).le.kup**2) .AND. (kk2(1,j,1).ge.kdn**2)) THEN
             rmp = 2*pi*randu(seed)                       ! Phase
             rmq = randu(seed)/sqrt(kk2(1,j,1)+rm1**2)**3 ! Amplitude

             ! Phi is in C2 and C1 is dPhi/dz
             DO k = 1, nz-Cz
                IF ( MODULO(kk, 2) .eq. 1 ) THEN
                C1(k,j,1) = C1(k,j,1) + rmq*rm1/Lz*(COS(rmp)+im*SIN(rmp))*(&
                      SINH(rm1*(z(k)/Lz-0.5))/COSH(0.5*rm1) +&
                      SIN(rm1*(z(k)/Lz-0.5))/COS(0.5*rm1))

                C2(k,j,1) = C2(k,j,1) + rmq*(COS(rmp)+im*SIN(rmp))*(&
                      COSH(rm1*(z(k)/Lz-0.5))/COSH(0.5*rm1) -&
                      COS(rm1*(z(k)/Lz-0.5))/COS(0.5*rm1))
                ELSE
                C1(k,j,1) = C1(k,j,1) + rmq*rm1/Lz*(COS(rmp)+im*SIN(rmp))*(&
                      COSH(rm1*(z(k)/Lz-0.5))/SINH(0.5*rm1) -&
                      COS(rm1*(z(k)/Lz-0.5))/SIN(0.5*rm1))

                C2(k,j,1) = C2(k,j,1) + rmq*(COS(rmp)+im*SIN(rmp))*(&
                      SINH(rm1*(z(k)/Lz-0.5))/SINH(0.5*rm1) -&
                      SIN(rm1*(z(k)/Lz-0.5))/SIN(0.5*rm1))
                ENDIF

                C1(k,ny-j+2,1) = conjg(C1(k,j,1))
                C2(k,ny-j+2,1) = conjg(C2(k,j,1))
             END DO

             ! Psi
             IF ( rphase ) THEN
                rmp = 2*pi*randu(seed)                     ! Phase
             ELSE IF ( MODULO(kk, 2) .eq. 0 ) THEN
                rmp = pi/2 + rmp
             ENDIF
             rmq = randu(seed)/sqrt(kk2(1,j,1)+kk**2*pi**2/Lz**2)**2 ! Amp
             DO k = 1, nz-Cz
                C3(k,j,1) = C3(k,j,1) + rmq*(COS(rmp)+im*SIN(rmp))*SIN(kk*pi*z(k)/Lz)
                C3(k,ny-j+2,1) = conjg(C3(k,j,1))
             END DO
          ENDIF
       ENDDO

       DO i = 2,iend
          DO j = 1,ny
             IF ((kk2(1,j,i).le.kup**2) .AND. (kk2(1,j,i).ge.kdn**2)) THEN
             rmp = 2*pi*randu(seed)                       ! Phase
             rmq = randu(seed)/sqrt(kk2(1,j,i)+rm1**2)**3 ! Amplitude

             ! Phi is in C2 and C1 is dPhi/dz
             DO k = 1, nz-Cz
                IF ( MODULO(kk, 2) .eq. 1 ) THEN
                C1(k,j,i) = C1(k,j,i) + rmq*rm1/Lz*(COS(rmp)+im*SIN(rmp))*(&
                      SINH(rm1*(z(k)/Lz-0.5))/COSH(0.5*rm1) +&
                      SIN(rm1*(z(k)/Lz-0.5))/COS(0.5*rm1))

                C2(k,j,i) = C2(k,j,i) + rmq*(COS(rmp)+im*SIN(rmp))*(&
                      COSH(rm1*(z(k)/Lz-0.5))/COSH(0.5*rm1) -&
                      COS(rm1*(z(k)/Lz-0.5))/COS(0.5*rm1))
                ELSE
                C1(k,j,i) = C1(k,j,i) + rmq*rm1/Lz*(COS(rmp)+im*SIN(rmp))*(&
                      COSH(rm1*(z(k)/Lz-0.5))/SINH(0.5*rm1) -&
                      COS(rm1*(z(k)/Lz-0.5))/SIN(0.5*rm1))

                C2(k,j,i) = C2(k,j,i) + rmq*(COS(rmp)+im*SIN(rmp))*(&
                      SINH(rm1*(z(k)/Lz-0.5))/SINH(0.5*rm1) -&
                      SIN(rm1*(z(k)/Lz-0.5))/SIN(0.5*rm1))
                ENDIF
             END DO

             ! Psi
             IF ( rphase ) THEN
                rmp = 2*pi*randu(seed)                     ! Phase
             ELSE IF ( MODULO(kk, 2) .eq. 0 ) THEN
                rmp = pi/2 + rmp
             ENDIF
             rmq = randu(seed)/sqrt(kk2(1,j,i)+kk**2*pi**2/Lz**2)**2 ! Amp
             DO k = 1, nz-Cz
                C3(k,j,i) = C3(k,j,i) + rmq*(COS(rmp)+im*SIN(rmp))*SIN(kk*pi*z(k)/Lz)
             END DO
             ENDIF
          END DO
       END DO
    ELSE
       DO i = ista,iend
          DO j = 1,ny
             IF ((kk2(1,j,i).le.kup**2) .AND. (kk2(1,j,i).ge.kdn**2)) THEN
             rmp = 2*pi*randu(seed)                        ! Phase
             rmq = randu(seed)/sqrt(kk2(1,j,i)+rm1**2)**3  ! Amplitude

             ! Phi is in C2 and C1 is dPhi/dz
             DO k = 1, nz-Cz
                IF ( MODULO(kk, 2) .eq. 1 ) THEN
                C1(k,j,i) = C1(k,j,i) + rmq*rm1/Lz*(COS(rmp)+im*SIN(rmp))*(&
                      SINH(rm1*(z(k)/Lz-0.5))/COSH(0.5*rm1) +&
                      SIN(rm1*(z(k)/Lz-0.5))/COS(0.5*rm1))

                C2(k,j,i) = C2(k,j,i) + rmq*(COS(rmp)+im*SIN(rmp))*(&
                      COSH(rm1*(z(k)/Lz-0.5))/COSH(0.5*rm1) -&
                      COS(rm1*(z(k)/Lz-0.5))/COS(0.5*rm1))
                ELSE
                C1(k,j,i) = C1(k,j,i) + rmq*rm1/Lz*(COS(rmp)+im*SIN(rmp))*(&
                      COSH(rm1*(z(k)/Lz-0.5))/SINH(0.5*rm1) -&
                      COS(rm1*(z(k)/Lz-0.5))/SIN(0.5*rm1))

                C2(k,j,i) = C2(k,j,i) + rmq*(COS(rmp)+im*SIN(rmp))*(&
                      SINH(rm1*(z(k)/Lz-0.5))/SINH(0.5*rm1) -&
                      SIN(rm1*(z(k)/Lz-0.5))/SIN(0.5*rm1))
                ENDIF
             END DO

             ! Psi
             IF ( rphase ) THEN
                rmp = 2*pi*randu(seed)                     ! Phase
             ELSE IF ( MODULO(kk, 2) .eq. 0 ) THEN
                rmp = pi/2 + rmp
             ENDIF
             rmq = randu(seed)/sqrt(kk2(1,j,i)+kk**2*pi**2/Lz**2)**2 ! Amp
             DO k = 1, nz-Cz
                C3(k,j,i) = C3(k,j,i) + rmq*(COS(rmp)+im*SIN(rmp))*SIN(kk*pi*z(k)/Lz)
             END DO
             ENDIF
          END DO
       END DO
    ENDIF
    END DO

    ! v normal
    CALL derivk(C2,C4,1)
    CALL derivk(C4,C5,1)
    CALL derivk(C2,C4,2)
    CALL derivk(C4,C6,2)
    state(solver%VELOCITY+2)%ccomp = -(C5+C6)                      !vz

    ! v tangential
    ! Poloidal
    CALL derivk(C1,C4,1)
    CALL derivk(C1,C5,2)
    state(solver%VELOCITY  )%ccomp = C4                            !vx
    state(solver%VELOCITY+1)%ccomp = C5                            !vy

    ! Toroidal
    CALL derivk(C3,C4,2)
    CALL derivk(C3,C5,1)
    state(solver%VELOCITY  )%ccomp = state(solver%VELOCITY  )%ccomp+C4
    state(solver%VELOCITY+1)%ccomp = state(solver%VELOCITY+1)%ccomp-C5

    ! 3D Fourier
    CALL fftp1d_real_to_complex_z(planfc, & !vx
                   state(solver%VELOCITY  )%ccomp,MPI_COMM_WORLD)
    CALL fftp1d_real_to_complex_z(planfc, & !vy
                   state(solver%VELOCITY+1)%ccomp,MPI_COMM_WORLD)
    CALL fftp1d_real_to_complex_z(planfc, & !vz
                   state(solver%VELOCITY+2)%ccomp,MPI_COMM_WORLD)

    ! Normalize
    CALL normvec(state(solver%VELOCITY  )%ccomp, &
                 state(solver%VELOCITY+1)%ccomp, &
                 state(solver%VELOCITY+2)%ccomp, &
                 u0,1)
    class default
      error stop "This solver does not support velocity field ICs"
    end select
    call solver%workspace_%free_complex_tmp(C1)
    call solver%workspace_%free_complex_tmp(C2)
    call solver%workspace_%free_complex_tmp(C3)
    call solver%workspace_%free_complex_tmp(C4)
    call solver%workspace_%free_complex_tmp(C5)
    call solver%workspace_%free_complex_tmp(C6)
  end subroutine init_cbnoisev


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Adds the laminar Couette profile to vx and vy, with the
  !! wall velocities of &velbound (c=1 is vx and c=2 is vy)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_couettev(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use boxsize
    use fft
    use mpivars
    use commtypes
    implicit none

    class (icCouette_v), intent   (in)          :: this
    class(EquationBase), intent(inout)          :: solver
    type   (GStateComp), intent(inout)          :: state(:)
    real   (kind=GP), pointer, dimension(:,:,:) :: R1
    real   (kind=GP)                            :: vsta,vend
    integer                                     :: c,i,j,k
    logical                                     :: bret

    call solver%workspace_%get_real_tmp(R1,bret)
    select type (solver)
    class is (VelocityBase)
    do c = 1,2
      vsta = solver%vzsta_(c)
      vend = solver%vzend_(c)
      CALL fftp3d_complex_to_real(planfc,state(solver%VELOCITY+c-1)%ccomp, &
                     R1,MPI_COMM_WORLD)
      R1 = R1/nx/ny/nz
!$omp parallel do collapse(2) private (i)
      DO k = ksta,kend
         DO j = 1,ny
            DO CONCURRENT (i=1:nx)
               R1(i,j,k) = R1(i,j,k)+(vend-vsta)*z(k)/Lz+vsta
            END DO
         END DO
      END DO
      CALL fftp3d_real_to_complex(planfc,R1, &
                     state(solver%VELOCITY+c-1)%ccomp,MPI_COMM_WORLD)
    end do
    class default
      error stop "This solver does not support velocity field ICs"
    end select
    call solver%workspace_%free_real_tmp(R1)
  end subroutine init_couettev


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Adds the laminar Poiseuille profiles fx z (Lz-z)/(2 nu)
  !! to vx and fy z (Lz-z)/(2 nu) to vy
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !   fx: amplitude of the forcing along x (0 by default)
  !   fy: amplitude of the forcing along y (0 by default)
  !   nu: kinematic viscosity
  subroutine init_poiseuillev(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use boxsize
    use fft
    use mpivars
    use commtypes
    implicit none

    class(icPoiseuille_v), intent   (in)        :: this
    class(EquationBase), intent(inout)          :: solver
    type   (GStateComp), intent(inout)          :: state(:)
    real   (kind=GP), pointer, dimension(:,:,:) :: R1
    real   (kind=GP)                            :: fx,fy,nu
    integer                                     :: i,j,k
    logical                                     :: bret

    namelist/ poiseuille_v / fx,fy,nu
    call solver%workspace_%get_real_tmp(R1,bret)
    select type (solver)
    class is (VelocityBase)
    ! Read parameters from a namelist in the input file
    fx = 0.0_GP; fy = 0.0_GP
    if ( myrank .eq. 0 ) then
      open(1,file=solver%infile_,status='unknown',form="formatted")
      read(1,NML=poiseuille_v)
      close(1)
    endif
    call mpi_bcast(fx,1,GC_REAL,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(fy,1,GC_REAL,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(nu,1,GC_REAL,0,MPI_COMM_WORLD,ierr)

    CALL fftp3d_complex_to_real(planfc,state(solver%VELOCITY)%ccomp, &
                   R1,MPI_COMM_WORLD)
    R1 = R1/nx/ny/nz
!$omp parallel do collapse(2) private (i)
    DO k = ksta,kend
       DO j = 1,ny
          DO CONCURRENT (i=1:nx)
             R1(i,j,k) = R1(i,j,k)-fx*z(k)*(z(k)-Lz)/(2*nu)
          END DO
       END DO
    END DO
    CALL fftp3d_real_to_complex(planfc,R1, & !vx
                   state(solver%VELOCITY)%ccomp,MPI_COMM_WORLD)

    CALL fftp3d_complex_to_real(planfc,state(solver%VELOCITY+1)%ccomp, &
                   R1,MPI_COMM_WORLD)
    R1 = R1/nx/ny/nz
!$omp parallel do collapse(2) private (i)
    DO k = ksta,kend
       DO j = 1,ny
          DO CONCURRENT (i=1:nx)
             R1(i,j,k) = R1(i,j,k)-fy*z(k)*(z(k)-Lz)/(2*nu)
          END DO
       END DO
    END DO
    CALL fftp3d_real_to_complex(planfc,R1, & !vy
                   state(solver%VELOCITY+1)%ccomp,MPI_COMM_WORLD)
    class default
      error stop "This solver does not support velocity field ICs"
    end select
    call solver%workspace_%free_real_tmp(R1)
  end subroutine init_poiseuillev

end module ic_velocity
