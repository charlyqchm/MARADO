module mxll_1D_mod

    use constants_mod
    use mxll_base_mod
    use classical_medium_mod

    implicit none

    type, extends(TMxll) :: TMxll_1D

        type(TClassicalMedium), allocatable :: media(:)

        integer               :: nx
        integer               :: boundaries
        integer               :: n_cpml_sections
        logical               :: cpml_pos(2) !Indicates if the rank has some of the
                                             ! 2 possible CPML positions.

        integer      , allocatable :: media_map(:)
        real(dp)     , allocatable :: Ex(:)
        real(dp)     , allocatable :: Ex_old(:)
        real(dp)     , allocatable :: Hy(:)
        real(dp)     , allocatable :: rotH_x(:)
        real(dp)     , allocatable :: eps_x(:)
        real(dp)     , allocatable :: Jx(:)
        real(dp)     , allocatable :: Jx_old(:)
        real(dp)     , allocatable :: dJx(:)
        real(dp)     , allocatable :: den_ez(:)
        real(dp)     , allocatable :: den_hz(:)
        
        !CPML variables
        real(dp), allocatable :: psiz_Exz(:)
        real(dp), allocatable :: psiz_Hyz(:)
        real(dp), allocatable :: be(:)
        real(dp), allocatable :: ce(:)
        real(dp), allocatable :: bh(:)
        real(dp), allocatable :: ch(:)

        !Medium stuff
        real(dp), allocatable :: PDx(:)
        real(dp), allocatable :: PLx(:,:)
        real(dp), allocatable :: PLx_old(:,:)

        contains
            procedure :: init => init_1Dgrid
            procedure :: kill => kill_1Dgrid
            procedure :: td_propagate_H_field => td_propagate_H_1Dfield
            procedure :: td_propagate_E_field => td_propagate_E_1Dfield

    end type TMxll_1D

contains

!###################################################################################################

    subroutine init_1Dgrid(this, grid_Ndims, npml, boundaries, dt, dr, mode, n_media,&
                         mpi_coords, mpi_dims)

        class(TMxll_1D), intent(inout) :: this
        integer        , intent(in)    :: grid_Ndims(3)
        integer        , intent(in)    :: npml
        integer        , intent(in)    :: boundaries(3)
        integer        , intent(in)    :: mode
        integer        , intent(in)    :: n_media
        integer        , intent(in)    :: mpi_coords(3)
        integer        , intent(in)    :: mpi_dims(3)
        real(dp)       , intent(in)    :: dt
        real(dp)       , intent(in)    :: dr

        real(dp), allocatable :: alphae(:), sige(:), kappae(:)
        real(dp), allocatable :: alphah(:), sigh(:), kappah(:)

        integer  :: nx
        integer  :: kk, k
        integer  :: n_max_poles
        integer  :: n_sec
        real(dp) :: sig_to_au
        real(dp) :: sigmaCPML
        logical  :: rank_with_cpml

        this%dimensions = 1

        sig_to_au =  C_to_au**2*sec_to_au/(kg_to_au*m_to_au**3)

        nx              = grid_Ndims(1)
        this%nx         = nx
        this%mode       = mode
        this%n_media    = n_media
        this%boundaries = boundaries(1)
        this%dr         = dr
        this%dt_eps0    = dt/eps0
        this%dt_mu0     = dt/mu0
        this%dt         = dt
        this%npml       = npml

        if (.not. allocated(this%Ex))       allocate(this%Ex(nx+1))
        if (.not. allocated(this%Ex_old))   allocate(this%Ex_old(nx+1))       
        if (.not. allocated(this%Hy))       allocate(this%Hy(0:nx))
        if (.not. allocated(this%Jx))       allocate(this%Jx(nx))
        if (.not. allocated(this%eps_x))    allocate(this%eps_x(nx))
        if (.not. allocated(this%Jx_old))   allocate(this%Jx_old(nx))
        if (.not. allocated(this%dJx))      allocate(this%dJx(nx))
        if (.not. allocated(this%den_ez))   allocate(this%den_ez(nx))
        if (.not. allocated(this%den_hz))   allocate(this%den_hz(nx))
        
        this%Ex        = M_ZERO
        this%Ex_old    = M_ZERO      
        this%Hy        = M_ZERO
        this%Jx        = M_ZERO
        this%Jx_old    = M_ZERO
        this%dJx       = M_ZERO
        this%den_ez    = M_ONE/dr
        this%den_hz    = M_ONE/dr
        this%eps_x     = M_ONE

        call read_init_media(this%media, this%n_media, this%eps_x, grid_Ndims, dr, &
                             this%media_map, this%nx, dt, mpi_coords, mpi_dims)

!Polarization grids are allocated even in the absence of a medium.
!This avoids unnecessary checks during the time propagation loop.
!TO-DO: Optimize memory usage later if needed.
        n_max_poles = 1

        do k=1,this%n_media
            if (this%media(k)%medium_type == DL_MEDIUM) then
                if (this%media(k)%n_poles > n_max_poles) then
                    n_max_poles = this%media(k)%n_poles
                end if
            end if
        end do

        if (.not. allocated(this%PDx)) allocate(this%PDx(nx))
        this%PDx   = M_ZERO

        if (.not. allocated(this%PLx))     allocate(this%PLx(nx, n_max_poles))
        if (.not. allocated(this%PLx_old)) allocate(this%PLx_old(nx, n_max_poles))
        this%PLx     = M_ZERO
        this%PLx_old   = M_ZERO

#ifdef USE_MPI
        this%cpml_pos(1) = (mpi_coords(1) == 0) .and.&
        this%boundaries == CPML_BOUNDARIES
        this%cpml_pos(2) = (mpi_coords(1) == mpi_dims(1)-1) .and.&
        this%boundaries == CPML_BOUNDARIES

        n_sec                = 1
        this%n_cpml_sections = n_sec
#else
        this%cpml_pos(1) = this%boundaries == CPML_BOUNDARIES
        this%cpml_pos(2) = this%boundaries == CPML_BOUNDARIES

        n_sec                = 2
        this%n_cpml_sections = n_sec
#endif
            
!Used only in the auxiliary grid mode to disable CPML on the first boundary.
!The auxiliary grid run always in serial.
        if (mode == AUX_GRID_MODE) then
            this%cpml_pos(1) = .false.
        end if

        if (this%cpml_pos(1) .or. this%cpml_pos(2)) then

            if (.not. allocated(this%psiz_Exz))  allocate(this%psiz_Exz(n_sec*npml))
            if (.not. allocated(this%psiz_Hyz))  allocate(this%psiz_Hyz(n_sec*(npml-1)))
            this%psiz_Exz  = 0.0d0
            this%psiz_Hyz  = 0.0d0

        end if

        rank_with_cpml = this%cpml_pos(1) .or. this%cpml_pos(2)

        if (rank_with_cpml) then
            if (.not. allocated(this%ce))        allocate(this%ce(npml))
            if (.not. allocated(this%be))        allocate(this%be(npml))
            if (.not. allocated(this%ch))        allocate(this%ch(npml))
            if (.not. allocated(this%bh))        allocate(this%bh(npml))
            if (.not. allocated(alphae))         allocate(alphae(npml))
            if (.not. allocated(alphah))         allocate(alphah(npml-1))
            if (.not. allocated(sige))           allocate(sige(npml))
            if (.not. allocated(sigh))           allocate(sigh(npml-1))
            if (.not. allocated(kappae))         allocate(kappae(npml))
            if (.not. allocated(kappah))         allocate(kappah(npml-1))
            

            sigmaCPML = 0.8 * (m + 1) / (dr * (mu0 / eps0)**0.5)

            do kk = 1, npml
                sige(kk)   = sigmaCPML * ((npml - kk) / (npml - 1.0))**m
                alphae(kk) = alphaCPML * sig_to_au * ((kk - 1) / (npml - 1.0))**ma
                kappae(kk) = 1.0 + (kappaCPML - 1.0) * ((npml - kk) / (npml - 1.0))**m
                this%be(kk)     = exp(-(sige(kk) / kappae(kk) + alphae(kk)) * dt / eps0)
                if ((sige(kk)==M_ZERO) .and.  &
                        (alphae(kk)==M_ZERO) .and.  &
                        (kk==npml)) then
                    this%ce(kk) = 0.0
                else
                    this%ce(kk) = sige(kk) * (this%be(kk) - 1.0) / &
                            (sige(kk) + kappae(kk) * alphae(kk)) / kappae(kk)
                end if
            end do
            
            do kk = 1, npml - 1
                sigh(kk)   = sigmaCPML * ((npml - kk - 0.5) / (npml - 1.0))**m
                alphah(kk) = alphaCPML * sig_to_au * ((kk - 0.5) / (npml - 1.0))**ma
                kappah(kk) = 1.0 + (kappaCPML - 1.0) * ((npml - kk - 0.5) / (npml - 1.0))**m
                this%bh(kk) = exp(-(sigh(kk) / kappah(kk) + alphah(kk)) * dt / eps0)
                this%ch(kk) = sigh(kk) * (this%bh(kk) - 1.0) / &
                        (sigh(kk) + kappah(kk) * alphah(kk)) / kappah(kk)
            end do

            if(this%cpml_pos(1)) then
                do k = 1, nx
                    if (k<=npml) then
                        this%den_ez(k) = 1.0 / (kappae(k) * dr)
                    endif
                end do

                do k = 1, nx
                    if (k<=(npml - 1)) then
                        this%den_hz(k) = 1.0 / (kappah(k) * dr)
                    endif
                end do
            end if

            if(this%cpml_pos(2)) then    
                kk = npml
                do k = 1, nx-1
                    if (k>=(nx + 1 - npml)) then
                        this%den_ez(k) = 1.0 / (kappae(kk) * dr)
                        kk = kk - 1
                    endif
                end do

                kk = npml - 1
                do k = 1, nx-1
                    if (k>=(nx + 1 - npml)) then
                        this%den_hz(k) = 1.0 / (kappah(kk) * dr)
                        kk = kk - 1
                    endif
                end do
            end if

        end if

        if (allocated(alphae)) deallocate(alphae)
        if (allocated(alphah)) deallocate(alphah)
        if (allocated(sige))   deallocate(sige)
        if (allocated(sigh))   deallocate(sigh)
        if (allocated(kappae)) deallocate(kappae)
        if (allocated(kappah)) deallocate(kappah)

    end subroutine init_1Dgrid

!###################################################################################################

    subroutine kill_1Dgrid(this)

        class(TMxll_1D), intent(inout) :: this
        integer :: i

        if (allocated(this%media)) then
            do i=1,size(this%media)
                call this%media(i)%kill_classical_medium()
            end do
            deallocate(this%media)
        end if

        if (allocated(this%Ex))        deallocate(this%Ex)
        if (allocated(this%Ex_old))    deallocate(this%Ex_old)       
        if (allocated(this%Hy))        deallocate(this%Hy)
        if (allocated(this%Jx))        deallocate(this%Jx)
        if (allocated(this%eps_x))     deallocate(this%eps_x)
        if (allocated(this%Jx_old))    deallocate(this%Jx_old)
        if (allocated(this%dJx))       deallocate(this%dJx)
        if (allocated(this%psiz_Exz))  deallocate(this%psiz_Exz)
        if (allocated(this%psiz_Hyz))  deallocate(this%psiz_Hyz)
        if (allocated(this%den_ez))    deallocate(this%den_ez)
        if (allocated(this%den_hz))    deallocate(this%den_hz)
        if (allocated(this%ce))        deallocate(this%ce)
        if (allocated(this%be))        deallocate(this%be)
        if (allocated(this%ch))        deallocate(this%ch)
        if (allocated(this%bh))        deallocate(this%bh)
        if (allocated(this%media_map)) deallocate(this%media_map)
        if (allocated(this%PDx))       deallocate(this%PDx)
        if (allocated(this%PLx))       deallocate(this%PLx)
        if (allocated(this%PLx_old))   deallocate(this%PLx_old)

    end subroutine kill_1Dgrid

!###################################################################################################

    subroutine td_propagate_H_1Dfield(this)

        class(TMxll_1D), intent(inout) :: this

        integer :: nx
        integer :: n_base
        integer :: n_sec
        integer :: npml
        integer :: i, ii

        nx    = this%nx
        npml  = this%npml
        n_sec = this%n_cpml_sections

        if (n_sec==1) n_base = 0
        if (n_sec==2) n_base = npml-1

#ifdef USE_MPI
        !MPI subroutines will handle the periodic boundaries.
#else
    if (this%boundaries == PERIODIC_BOUNDARIES) then
        this%Ex(nx+1) = this%Ex(1)
    end if
#endif

        !~~~~~~ Hy ~~~~~~~~!
        !$omp parallel default(shared) private(i)
        !$omp do schedule(static)
        do i=1, nx
            this%Hy(i) = this%Hy(i) + this%dt_mu0 * (this%Ex(i)-this%Ex(i+1))*this%den_hz(i)
        enddo
        !$omp end do
        !$omp end parallel

        if (this%cpml_pos(1)) then
            !  PML for the left side Hy
            do i=1,npml-1
                this%psiz_Hyz(i) = this%bh(i)*this%psiz_Hyz(i)+ &
                                    this%ch(i)*(this%Ex(i)-this%Ex(i+1))/this%dr
                this%Hy(i) = this%Hy(i)+this%dt_mu0*this%psiz_Hyz(i)
            enddo

        end if

        if (this%cpml_pos(2)) then
            !  PML for the right side Hy
            ii=n_sec*(npml-1)
            do i=nx+1-npml,nx-1
               this%psiz_Hyz(ii) = this%bh(ii-n_base)*this%psiz_Hyz(ii)+&
                                this%ch(ii-n_base)*(this%Ex(i)-this%Ex(i+1))/this%dr
                this%Hy(i) = this%Hy(i)+this%dt_mu0*this%psiz_Hyz(ii)
                ii=ii-1
            enddo
        end if

    end subroutine td_propagate_H_1Dfield

!###################################################################################################

    subroutine td_propagate_E_1Dfield(this, t)

        class(TMxll_1D), intent(inout) :: this
        integer     , intent(in)    :: t

        integer  :: nx
        integer  :: npml
        integer  :: i, ii
        integer  :: n_base
        integer  :: n_sec
        real(dp) :: rotH
        real(dp) :: Jx
        logical  :: no_medium

        
        nx   = this%nx
        npml = this%npml
        n_sec = this%n_cpml_sections
        
        if (n_sec==1) n_base = 0
        if (n_sec==2) n_base = npml

#ifdef USE_MPI
        !MPI subroutines will handle the periodic boundaries        
#else

        if (this%boundaries == PERIODIC_BOUNDARIES) then
            this%Hy(0)     = this%Hy(nx)
        end if

#endif

        !$omp parallel default(shared) private(i, rotH, Jx, no_medium)
        !$omp do schedule(static)
        do i=1,nx
            rotH       = (this%Hy(i-1)-this%Hy(i))*this%den_ez(i)

            no_medium = .false.

            call get_medium_polarization(this%media, this%media_map(i), &
                                            this%PDx(i), this%PLx(i,:), this%PLx_old(i,:), &
                                            this%Ex(i), this%Ex_old(i), rotH, no_medium)
            if (no_medium) then

                Jx = this%Jx(i) + (this%time - this%t_skip) * this%dJx(i)

                this%Ex(i) = this%Ex(i) + this%dt_eps0*this%eps_x(i)*rotH - &
                             this%dt_eps0*this%eps_x(i)*Jx
            end if

        end do             
        !$omp end do
        !$omp end parallel

        !  PML for the left side Ex
        if (this%cpml_pos(1)) then
            do i=2,npml
                rotH             = (this%Hy(i-1)-this%Hy(i))/this%dr
                this%psiz_Exz(i) = this%be(i)*this%psiz_Exz(i)+this%ce(i)*rotH
                this%Ex(i)       = this%Ex(i) + this%dt_eps0*this%psiz_Exz(i)
            enddo

        end if
        !  PML for right side Ex
        if (this%cpml_pos(2)) then
            ii=n_sec*npml
            do i=nx+1-npml,nx-1
                rotH              = (this%Hy(i-1)-this%Hy(i))/this%dr
                this%psiz_Exz(ii) = this%be(ii-n_base)*this%psiz_Exz(ii)+this%ce(ii-n_base)*rotH
                this%Ex(i)       = this%Ex(i)+this%dt_eps0*this%psiz_Exz(ii)
                ii=ii-1
            enddo
        end if


    end subroutine td_propagate_E_1Dfield

!###################################################################################################

end module mxll_1D_mod