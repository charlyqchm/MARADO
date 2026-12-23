module input_mod

    use constants_mod

    implicit none

    ! Mxll boundary conditions: "close", "periodic", "cpml", "none"
    character(len = 10):: mxll_boundaries(3)    = "none"
    ! Mxll 2D mode: "TMz", "TEz", "full", "none"
    character(len = 10):: mxll_2D_mode          = "none"
    ! Mxll dimensions: 1, 2, 3
    integer            :: mxll_dimensions       = 1
    ! Mxll PML thickness in number of grid points.
    integer            :: mxll_npml             = 19
    ! Number of media to check in the "medium_xxxx.in" file.
    integer            :: mxll_n_media          = 0
    ! Number of quantum groups to check in the "mol_group_xxxxxxx.in" file.
    integer            :: mxll_n_q_groups       = 0
    ! Number of detectors to check in the "detectors.in" file.
    integer            :: mxll_n_detectors      = 0
    ! Number of MPI processes per axis, when running in parallel.
    integer            :: mpi_procs_per_axis(3) = 1
    ! Size of each dimension in nm for the Mxll simulation box. The origin is always moved at the center of the box.
    real(dp)           :: mxll_box_size(3)      = 0.0d0
    ! Total simulation time in fs.
    real(dp)           :: mxll_total_time       = 1.0
    ! Spatial step in nm.
    real(dp)           :: mxll_dr               = 1.0
    ! Time step in fs. It will be automatically reduced if it is larger than the stability limit for the Maxwell solver (dr/(2*c)).
    real(dp)           :: mxll_dt               = 10.0E10
    ! Quantum time step in fs.
    real(dp)           :: mxll_dt_q             = 0.01
    ! Printing time step for the detectors in fs.
    real(dp)           :: mxll_dt_det_print     = 0.0
    ! Printing time step for the quantum systems in fs.
    real(dp)           :: mxll_dt_q_print       = 0.0
    ! Density factor in units of 1/nm^3.
    real(dp)           :: mxll_density_factor   = 1.0e-3
    ! Relative permittivity of the medium (for now, it is not used).
    real(dp)           :: mxll_eps_r            = 1.0d0
    ! Frequency of Euler steps in the propagation of the quantum system.
    integer            :: mxll_freq_euler_steps       = 0

contains

subroutine read_input_file(boundaries, mode_2D, dimensions, npml, grid_Ndims, &
                           Nt, dr, dt, dt_q, density_factor, mpi_dims, eps_r, n_media, &
                           n_q_groups, n_detectors, dt_det_print, dt_q_print, freq_euler_steps)
    
    integer   , intent(out) :: boundaries(3)
    integer   , intent(out) :: mode_2D
    integer   , intent(out) :: dimensions
    integer   , intent(out) :: npml
    integer   , intent(out) :: grid_Ndims(3)
    integer   , intent(out) :: Nt
    integer   , intent(out) :: n_media
    integer   , intent(out) :: n_q_groups
    integer   , intent(out) :: n_detectors
    integer   , intent(out) :: freq_euler_steps
    real(dp)  , intent(out) :: dr
    real(dp)  , intent(out) :: dt
    real(dp)  , intent(out) :: dt_q
    real(dp)  , intent(out) :: density_factor
    real(dp)  , intent(out) :: eps_r
    real(dp)  , intent(out) :: dt_det_print
    real(dp)  , intent(out) :: dt_q_print
    integer   , intent(out) :: mpi_dims(3)
    integer :: ierr, funit
    integer :: i 

    namelist /MARADO/ mxll_boundaries, mxll_2D_mode, mxll_dimensions, mxll_npml, &
                         mxll_box_size, mxll_total_time, mxll_dr, mxll_dt, mxll_dt_q, &
                         mxll_density_factor, mxll_eps_r, mxll_n_media, mxll_n_q_groups, &
                         mxll_n_detectors, mxll_dt_det_print, &
                         mxll_dt_q_print, mxll_freq_euler_steps, mpi_procs_per_axis

    
    ! Check whether file exists.
    inquire (file="inp", iostat=ierr)
    
    if (ierr /= 0) then
        write (*, '("Error: input file inp does not exist")')
        error stop
    end if
    
    ! Open and read Namelist file.
    open (action='read', file="inp", iostat=ierr, newunit=funit)
    read (nml=MARADO, iostat=ierr, unit=funit)
    if (ierr /= 0) write (*, '("Error: invalid Namelist format")')
    
    close (funit)

#ifdef USE_MPI

    mpi_dims(1) = mpi_procs_per_axis(1)
    mpi_dims(2) = mpi_procs_per_axis(2)
    mpi_dims(3) = mpi_procs_per_axis(3)

    grid_Ndims(1)  = nint(mxll_box_size(1)/mxll_dr/mpi_dims(1))
    grid_Ndims(2)  = nint(mxll_box_size(2)/mxll_dr/mpi_dims(2))
    grid_Ndims(3)  = nint(mxll_box_size(3)/mxll_dr/mpi_dims(3))

#else

    mpi_dims(1) = 1
    mpi_dims(2) = 1
    mpi_dims(3) = 1

    grid_Ndims(1)  = nint(mxll_box_size(1)/mxll_dr)
    grid_Ndims(2)  = nint(mxll_box_size(2)/mxll_dr)
    grid_Ndims(3)  = nint(mxll_box_size(3)/mxll_dr)

#endif

    dimensions     = mxll_dimensions
    npml           = mxll_npml
    n_media        = mxll_n_media
    n_q_groups     = mxll_n_q_groups
    n_detectors    = mxll_n_detectors
    dr             = mxll_dr * nm_to_au
    dt             = MIN(dr/(2.0*c0), mxll_dt*fs_to_au)
    dt_q           = mxll_dt_q * fs_to_au
    Nt             = INT((DBLE(mxll_total_time)*fs_to_au)/(dt))
    density_factor = mxll_density_factor/(nm_to_au)**3
    eps_r          = mxll_eps_r

    if (n_detectors == 0) then
        write(*, *) "Warning: No detectors specified."
    else if (n_detectors < 0) then
        write(*, *) "Error: n_detectors must be non-negative."
        stop
    end if

    if (mxll_freq_euler_steps <= 0) then
        freq_euler_steps = Nt+1
    else
        freq_euler_steps = mxll_freq_euler_steps
    end if

    if (dt > dt_q .and. (mxll_n_q_groups > 0)) then
        write(*, '("Error: Mxll time step dt must be smaller than or equal to the quantum system time step dt_q")')
        stop
    end if

    if (mxll_dt_det_print == M_ZERO .and. mxll_n_detectors > 0) then
        dt_det_print = dt
        write(*, '("Warning: No printing time step (mxll_dt_det_print) for detectors specified")')
        write(*, '("         Setting it equal to the Mxll time step mxll_dt = ", &
              E12.4, "fs")') dt_det_print * au_to_fs
    else if ((mxll_dt_det_print < dt*au_to_fs) .and. (mxll_n_detectors > 0)) then
        write(*, '("Error: mxll_dt_det_print must be greater than or equal to the Mxll time step mxll_dt = ", &
              E12.4, "fs")') dt * au_to_fs
        stop
    else if (mxll_n_detectors > 0) then
        dt_det_print   = mxll_dt_det_print*fs_to_au
    end if
    

    dt_q_print = mxll_dt_q_print*fs_to_au


    select case (mxll_2D_mode)
    case ("TMz")
        mode_2D = TMZ_2D_MODE
    case ("TEz")
        mode_2D = TEZ_2D_MODE
    case ("full")
        mode_2D = FULL_2D_MODE
    case ("none")
        if (dimensions == 2) then
            write (*, '("none option selected for mxll_2D_mode")')
            error stop
        else if(dimensions == 1 .or. dimensions == 3) then
            mode_2D = FULL_2D_MODE
        end if
    case default
        write (*, '("mxll_2D_mode: ", A)') mxll_2D_mode
        write (*, '("Error: invalid 2D mode")')
        error stop
    end select

    do i=1,3
        select case (mxll_boundaries(i))
        case ("close")
            boundaries(i) = CLOSE_BOUNDARIES
        case ("periodic")
            boundaries(i) = PERIODIC_BOUNDARIES
        case ("cpml")
            boundaries(i) = CPML_BOUNDARIES
        case ("none")
            boundaries(i) = CLOSE_BOUNDARIES
            write (*, '("none option selected for boundary condition in axis ", I0)') i
        case default
            write (*, '("Error: invalid boundary condition in axis ", I0)') i
            error stop
        end select
    end do

#ifdef USE_MPI

    if (boundaries(1) == CPML_BOUNDARIES) then

        if (mpi_dims(1) == 1) then
            write (*, '("Error: CPML boundaries require more than one MPI process in the x-direction")')
            error stop
        end if

        if (npml > grid_Ndims(1)) then
            write (*, '("Error: npml exceeds the grid size in the x-dimension of the local rank grid")')
            error stop
        end if

    end if

    if (boundaries(2) == CPML_BOUNDARIES .and. dimensions > 1) then

        if (mpi_dims(2) == 1) then
            write (*, '("Error: CPML boundaries require more than one MPI process in the y-direction")')
            error stop
        end if

        if (npml > grid_Ndims(2)) then
            write (*, '("Error: npml exceeds the grid size in the y-dimension of the local rank grid")')
            error stop
        end if

    end if

    if (boundaries(3) == CPML_BOUNDARIES .and. dimensions == 3) then

        if (mpi_dims(3) == 1) then
            write (*, '("Error: CPML boundaries require more than one MPI process in the z-direction")')
            error stop
        end if

        if (npml > grid_Ndims(3)) then
            write (*, '("Error: npml exceeds the grid size in the z-dimension of the local rank grid")')
            error stop
        end if

    end if

#endif

end subroutine read_input_file

subroutine set_q_print_interval(dt_q_print, dt_q, n_skip_steps, t_q_print, myrank)

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    real(dp), intent(in) :: dt_q_print, dt_q
    integer, intent(in) :: n_skip_steps, myrank
    integer, intent(out) :: t_q_print
    real(dp) :: ratio, tolerance
    integer :: n_q_print

    if (.not. ieee_is_finite(dt_q_print)) then
        write(*, *) "Error: mxll_dt_q_print must be finite."
        error stop
    end if

    if (dt_q_print == M_ZERO) then
        n_q_print = 1
        if (myrank == 0) then
            write(*, '("Warning: No printing time step (mxll_dt_q_print) for quantum system specified")')
            write(*, '("         Setting it equal to the quantum system time step dt_q = ", &
                  E12.4, "fs")') dt_q * au_to_fs
        end if
    else
        ratio = dt_q_print/dt_q
        if (.not. ieee_is_finite(ratio)) then
            write(*, *) "Error: mxll_dt_q_print is too large."
            error stop
        end if
        ! Treat roundoff around an exact multiple as that multiple.
        tolerance = 4.0_dp*epsilon(ratio)*max(1.0_dp, abs(ratio))
        if (ratio < 1.0_dp - tolerance) then
            write(*, '("Error: mxll_dt_q_print must be greater than or equal to the quantum system time step dt_q = ", &
                  E12.4, "fs")') dt_q * au_to_fs
            error stop
        end if
        if (ratio - tolerance > real(huge(t_q_print)/n_skip_steps, dp)) then
            write(*, *) "Error: mxll_dt_q_print is too large."
            error stop
        end if
        n_q_print = max(1, ceiling(ratio - tolerance))
        if (myrank == 0 .and. abs(real(n_q_print, dp) - ratio) > tolerance) then
            write(*, '("Quantum printing time step rounded up to ", E12.4, "fs")') &
                  real(n_q_print, dp)*dt_q*au_to_fs
        end if
    end if

    t_q_print = n_q_print*n_skip_steps

end subroutine set_q_print_interval

end module input_mod