module write_fields_subs_mod

    use constants_mod
    use mxll_1D_mod
    use mxll_2D_mod
    use mxll_3D_mod
    use detector_mod
#ifdef USE_MPI
    use mpi
#endif

    implicit none

contains

#ifdef USE_MPI
! Initializes the metadata needed to gather the detector data from all MPI ranks.
! This includes the number of data points per rank and the displacements for gathering the data.
subroutine gather_ranks_metadata(detector, myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
    type(TDetector) , intent(in)                :: detector
    integer         , intent(in)                :: myrank
    integer         , intent(inout)             :: ranks_counts(:)  ! filled by MPI_Gather on rank 0
    integer         , intent(inout)             :: ranks_displs(:)

    real(dp)        , allocatable, intent(out)  :: data_row(:)      ! deallocated on entering the subroutine, allocated on exit
    real(dp)        , allocatable, intent(out)  :: data_row_loc(:)  ! deallocated on entering the subroutine, allocated on exit
    integer         ,              intent(out)  :: data_row_size    ! resetted on entering the subroutine, set on exit

    integer                                     :: nprocs_mpi, n, ierr ! Can be local variables

    nprocs_mpi = size(ranks_counts)
    call MPI_Gather(detector%nd,    1, MPI_INTEGER,     &   ! detector%nd: what to send, 1: how many items to send, MPI_INTEGER: what type of data to send
                    ranks_counts,   1, MPI_INTEGER,     &   ! ranks_counts: where to store the received data, 1: how many items to receive from each rank, MPI_INTEGER: what type of data to receive
                    0, MPI_COMM_WORLD, ierr)                ! 0: root rank, MPI_COMM_WORLD: which set of ranks to communicate with, ierr: error code
    if (ierr /= MPI_SUCCESS) then
        write(*, *) "Error: MPI gather of detector metadata failed, ierr =", ierr
        error stop
    endif

    data_row_size = 0
    if (myrank == 0) then
        ranks_displs(1) = 0
        do n = 2, nprocs_mpi
            ranks_displs(n) = ranks_displs(n-1) + ranks_counts(n-1)
        end do
        data_row_size = sum(ranks_counts) ! Total number of data points across all ranks (i.e. the size of the output array)
    endif

    allocate(data_row(data_row_size))
    allocate(data_row_loc(detector%nd))
endsubroutine

! Line detectors: gathers the local detector data of every rank into data_row on rank 0 and writes it to funit
! as a single row (no newline is written at the end).
! fmt is the format of each value (e.g. '(ES0.16,3X)'), it defaults to '(F10.3,3X)'.
subroutine gather_ranks_data_and_write_line(funit, detector, myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size, fmt)
    integer         , intent(in)                :: funit
    type(TDetector) , intent(in)                :: detector
    integer         , intent(in)                :: myrank
    integer         , intent(in)                :: ranks_counts(:)
    integer         , intent(in)                :: ranks_displs(:)
    real(dp)        , allocatable, intent(in)   :: data_row_loc(:)
    integer         ,              intent(in)   :: data_row_size
    real(dp)        , allocatable, intent(inout):: data_row(:)
    character(len=*), optional   , intent(in)   :: fmt

    character(len=:), allocatable               :: fmt_loc
    integer                                     :: n, ierr

    if (present(fmt)) then
        fmt_loc = fmt
    else
        fmt_loc = '(F10.3,3X)'
    endif

    call MPI_Gatherv(data_row_loc, detector%nd, MPI_DOUBLE_PRECISION, &
        data_row, ranks_counts, ranks_displs, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) then
        write(*, *) "Error: MPI gather of detector line data failed, ierr =", ierr
        error stop
    endif
    if (myrank == 0) then
        do n = 1, data_row_size
            write(funit, fmt_loc, advance='no') data_row(n)
        end do
    endif
endsubroutine

! Plane detectors: gathers the local detector data and the global grid indices of every rank on rank 0,
! places each value at its position in the plane and writes the plane to funit, one point per line:
!     coord_a  coord_b  value
! a and b are the two in-plane axes: b is the outer (slow) loop, a the inner (fast) loop.
!   ag_loc, bg_loc : global grid indices along a and b of the local detector points (size detector%nd)
!   na_tot, nb_tot : total number of grid points along a and b, used to centre the coordinates
!   swap_ab        : if .true. the coordinates are written as "coord_b  coord_a  value" (default .false.)
!   fmt            : format of each value (e.g. '(ES0.16,3X)'), as in gather_ranks_data_and_write_line.
!                    If not present the line is written list-directed (write(funit, *)), as in the serial code.
! e.g. XY plane -> (ig, jg, nx_tot, ny_tot), YZ plane -> (jg, kg, ny_tot, nz_tot),
!      ZX plane -> (ig, kg, nx_tot, nz_tot, swap_ab=.true.)
subroutine gather_ranks_data_and_write_plane(funit, detector, myrank, ranks_counts, ranks_displs, data_row, data_row_loc, &
                                             data_row_size, ag_loc, bg_loc, na_tot, nb_tot, dr, swap_ab, fmt)
    integer         , intent(in)                :: funit
    type(TDetector) , intent(in)                :: detector
    integer         , intent(in)                :: myrank
    integer         , intent(in)                :: ranks_counts(:)
    integer         , intent(in)                :: ranks_displs(:)
    real(dp)        , allocatable, intent(in)   :: data_row_loc(:)
    integer         ,              intent(in)   :: data_row_size
    real(dp)        , allocatable, intent(inout):: data_row(:)
    integer         ,              intent(in)   :: ag_loc(:), bg_loc(:)
    integer         ,              intent(in)   :: na_tot, nb_tot
    real(dp)        ,              intent(in)   :: dr
    logical         , optional   , intent(in)   :: swap_ab
    character(len=*), optional   , intent(in)   :: fmt

    integer         , allocatable               :: ag_all(:), bg_all(:) ! global indices gathered on rank 0
    real(dp)        , allocatable               :: plane_buf(:, :)      ! plane data on rank 0
    integer                                     :: ag_min, ag_max, bg_min, bg_max, aa, bb
    real(dp)                                    :: a_coord, b_coord
    real(dp)                                    :: row(3)               ! coord, coord, value of one output line
    logical                                     :: swap_loc
    integer                                     :: n, m, ierr

    swap_loc = .false.
    if (present(swap_ab)) swap_loc = swap_ab

    allocate(ag_all(data_row_size), bg_all(data_row_size))

    call MPI_Gatherv(data_row_loc, detector%nd, MPI_DOUBLE_PRECISION, &
                     data_row, ranks_counts, ranks_displs, MPI_DOUBLE_PRECISION, &
                     0, MPI_COMM_WORLD, ierr)
    call MPI_Gatherv(ag_loc, detector%nd, MPI_INTEGER, &
                     ag_all, ranks_counts, ranks_displs, MPI_INTEGER, &
                     0, MPI_COMM_WORLD, ierr)
    call MPI_Gatherv(bg_loc, detector%nd, MPI_INTEGER, &
                     bg_all, ranks_counts, ranks_displs, MPI_INTEGER, &
                     0, MPI_COMM_WORLD, ierr)

    if (myrank == 0 .and. data_row_size > 0) then

        ag_min = minval(ag_all); ag_max = maxval(ag_all)
        bg_min = minval(bg_all); bg_max = maxval(bg_all)

        allocate(plane_buf(ag_min:ag_max, bg_min:bg_max))
        plane_buf = 0.0_dp

        do n = 1, data_row_size
            plane_buf(ag_all(n), bg_all(n)) = data_row(n)
        end do

        do bb = bg_min, bg_max
            b_coord = (bb*dr - int(nb_tot/2)*dr)*au_to_nm
            do aa = ag_min, ag_max
                a_coord = (aa*dr - int(na_tot/2)*dr)*au_to_nm
                if (swap_loc) then
                    row = [b_coord, a_coord, plane_buf(aa, bb)]
                else
                    row = [a_coord, b_coord, plane_buf(aa, bb)]
                endif

                if (present(fmt)) then
                    do m = 1, 3
                        write(funit, fmt, advance='no') row(m)
                    end do
                    write(funit, *)
                else
                    write(funit, *) row
                endif
            end do
        end do
    endif
endsubroutine
#endif

subroutine write_1D_header(detectors, n_detectors, time, print_det_step, &
                            dr, grid_Ndims, mpi_dims, mpi_coords, myrank)

    type(TDetector) , intent(in) :: detectors(n_detectors)
    integer         , intent(in) :: n_detectors
    integer         , intent(in) :: print_det_step
    integer         , intent(in) :: myrank
    integer         , intent(in) :: grid_Ndims(3)
    integer         , intent(in) :: mpi_dims(3)
    integer         , intent(in) :: mpi_coords(3)
    real(dp)        , intent(in) :: time
    real(dp)        , intent(in) :: dr

    integer  :: i, n, i_ndx, nx, nx_tot
    real(dp) :: z

    character(len=20) :: directory = "./output_detector"
    character(len=20) :: number
    character(len=10)  :: field_name
    character(len=99) :: full_dirname
    integer           :: ierr, funit

#ifdef USE_MPI
    integer :: nprocs_mpi, data_row_size
    integer, allocatable :: ranks_counts(:), ranks_displs(:)
    real(dp), allocatable :: data_row(:), data_row_loc(:)
#endif

    if (print_det_step /= 0) return

    nx = grid_Ndims(1)
    nx_tot = nx*mpi_dims(1)

#ifdef USE_MPI
    nprocs_mpi = mpi_dims(1)*mpi_dims(2)*mpi_dims(3)
    allocate(ranks_counts(nprocs_mpi), ranks_displs(nprocs_mpi))
#endif

    do i = 1, n_detectors
        if (detectors(i)%detector_type /= LINE_Z_DETECTOR) cycle

        write(number, '(I7.7)') i
        field_name = detectors(i)%f_ch
        full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_z.dat"
        funit = 0

#ifdef USE_MPI
        call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                                   data_row, data_row_loc, data_row_size)
        if (myrank == 0) then
#endif
            open(newunit=funit, file=trim(full_dirname), status='replace', action='write', iostat=ierr)
            if (ierr /= 0) then
                write(*, *) "Error: Could not open file for writing: ", trim(full_dirname)
                error stop
            endif
            write(funit, '("# Direction = ", A, "   Shift-X = ", F10.3, " (nm)", "   Shift-Y = ", F10.3, " (nm)")') &
                "z", 0.0_dp, 0.0_dp
            write(funit, '(A)', advance='no') '# '
#ifdef USE_MPI
        endif
#endif

        do n = 1, detectors(i)%nd
            i_ndx = detectors(i)%indx_list(n,1)
            z = ((i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr)*au_to_nm
#ifdef USE_MPI
            data_row_loc(n) = z
#else
            write(funit, '(F10.3,3X)', advance='no') z
#endif
        end do

#ifdef USE_MPI
        call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                                              data_row, data_row_loc, data_row_size)
        if (myrank == 0) then
#endif
            write(funit, *)
            write(funit, '("# Time (fs)   ", A, " (", A, ")")') trim(field_name), detectors(i)%unit_ch
            close(funit)
#ifdef USE_MPI
        endif
#endif
    end do

end subroutine write_1D_header

!###################################################################################################
subroutine write_1D_field(detectors, mxll, n_detectors, print_det_step, time, &
                          dr, grid_Ndims, mpi_dims, mpi_coords, myrank)

    type(TDetector) , intent(in) :: detectors(n_detectors)
    class(TMxll_1D) , intent(in) :: mxll
    integer         , intent(in) :: n_detectors
    integer         , intent(in) :: print_det_step
    integer         , intent(in) :: myrank
    integer         , intent(in) :: grid_Ndims(3)
    integer         , intent(in) :: mpi_dims(3)
    integer         , intent(in) :: mpi_coords(3)
    real(dp)        , intent(in) :: dr
    real(dp)        , intent(in) :: time

    integer  :: n
    integer  :: i
    integer  :: i_ndx
    real(dp) :: field_value

    character(len=20) :: directory = "./output_detector"
    character(len=20) :: number
    character(len=2)  :: field_name
    character(len=99) :: full_dirname
    integer           :: ierr, funit

#ifdef USE_MPI
    integer :: nprocs_mpi, data_row_size
    integer, allocatable :: ranks_counts(:), ranks_displs(:)
    real(dp), allocatable :: data_row(:), data_row_loc(:)
#endif

#ifdef USE_MPI
    nprocs_mpi = mpi_dims(1)*mpi_dims(2)*mpi_dims(3)
    allocate(ranks_counts(nprocs_mpi), ranks_displs(nprocs_mpi))
    ! Rank 0 must finish creating detector headers before any rank writes.
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) then
        write(*, *) "Error: MPI barrier failed before writing 1D detectors, ierr =", ierr
        error stop
    endif
#endif

    do i = 1, n_detectors

        write(number, '(I7.7)') i

        select case(detectors(i)%detector_type)

        case (POINT_DETECTOR)
            if (.not. detectors(i)%detect_rank) cycle

            select case (detectors(i)%field)
                
            case (Ex_FIELD)

                full_dirname = trim(directory) // "_" // trim(number) // "/point" // ".dat"

                open(newunit=funit, file=trim(full_dirname), status='old', &
                    action='write', position='append', iostat=ierr)

                i_ndx = detectors(i)%indx_list(1,1)
                write(funit, *) time*au_to_fs, mxll%Ex(i_ndx) * au_to_E
                close(funit)

            case (Hy_FIELD)

                full_dirname = trim(directory) // "_" // trim(number) // "/point.dat"
                open(newunit=funit, file=trim(full_dirname), status='old', &
                    action='write', position='append', iostat=ierr)

                i_ndx = detectors(i)%indx_list(1,1)
                write(funit, *) time*au_to_fs, 0.5*(mxll%Hy(i_ndx-1)+mxll%Hy(i_ndx)) * au_to_H
                close(funit)

            end select

        case (LINE_Z_DETECTOR)
            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_z.dat"
            funit = 0

#ifdef USE_MPI
            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                                       data_row, data_row_loc, data_row_size)
            if (myrank == 0) then
#endif
            open(newunit=funit, file=trim(full_dirname), status='old', &
                 position='append', action='write', iostat=ierr)
            if (ierr /= 0) then
                write(*, *) "Error: Could not open file for writing: ", trim(full_dirname)
                error stop
            endif
            write(funit, '(ES0.16,3X)', advance='no') time*au_to_fs
#ifdef USE_MPI
            endif
#endif

            do n = 1, detectors(i)%nd
                i_ndx = detectors(i)%indx_list(n,1)
                select case (detectors(i)%field)
                case (Ex_FIELD)
                    field_value = mxll%Ex(i_ndx) * au_to_E
                case (Hy_FIELD)
                    field_value = 0.5*(mxll%Hy(i_ndx-1)+mxll%Hy(i_ndx)) * au_to_H
                case default
                    write(*, *) "Error: Unsupported field for 1D line detector"
                    error stop
                end select
#ifdef USE_MPI
                data_row_loc(n) = field_value
#else
                write(funit, '(ES0.16,3X)', advance='no') field_value
#endif
            end do

#ifdef USE_MPI
            call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                                                  data_row, data_row_loc, data_row_size, fmt='(ES0.16,3X)')
            if (myrank == 0) then
#endif
            write(funit, *)
            close(funit)
#ifdef USE_MPI
            endif
#endif
        end select
    end do

end subroutine write_1D_field

!###################################################################################################

subroutine write_2D_headers(detectors, n_detectors, print_det_step, time, &
                            dr, grid_Ndims, mpi_dims, mpi_coords, myrank)

    type(TDetector) , intent(in) :: detectors(n_detectors)
    integer         , intent(in) :: n_detectors
    integer         , intent(in) :: myrank
    integer         , intent(in) :: grid_Ndims(3)
    integer         , intent(in) :: mpi_dims(3)
    integer         , intent(in) :: mpi_coords(3)
    integer         , intent(in) :: print_det_step
    real(dp)        , intent(in) :: dr
    real(dp)        , intent(in) :: time

    integer  :: n
    integer  :: i
    integer  :: i_ndx, j_ndx
    integer  :: nx, ny
    integer  :: nx_tot, ny_tot
    real(dp) :: x, y
    real(dp) :: coor_val

    character(len=20) :: directory = "./output_detector"
    character(len=20) :: number
    character(len=20) :: print_number
    character(len=2)  :: field_name
    character(len=1)  :: coor_head
    character(len=1) :: coor_write
    character(len=99) :: full_dirname
    integer           :: ierr, funit

#ifdef USE_MPI
    integer :: nprocs_mpi

    real(dp)        , allocatable :: data_row(:)        ! row to append to line detector file, can either be a x, y, z detector data it is just a buffer.
    real(dp)        , allocatable :: data_row_loc(:)    ! local data for each rank
    integer         , allocatable :: ranks_counts(:)    ! number of data points per rank
    integer         , allocatable :: ranks_displs(:)    ! displacements for the data points per rank
    integer                       :: data_row_size      ! total size of the data_row array, which is the sum of ranks_counts
#endif

#ifdef USE_MPI
    nprocs_mpi = mpi_dims(1)*mpi_dims(2)*mpi_dims(3)
    allocate(ranks_counts(nprocs_mpi), ranks_displs(nprocs_mpi))
#endif

    nx = grid_Ndims(1)
    ny = grid_Ndims(2)

    nx_tot = grid_Ndims(1)*mpi_dims(1)
    ny_tot = grid_Ndims(2)*mpi_dims(2)

    do i = 1, n_detectors

        field_name = detectors(i)%f_ch
        write(number, '(I7.7)') i
        write(print_number, '(I9.9)') print_det_step

        select case(detectors(i)%detector_type)
        case (LINE_X_DETECTOR)
            if (print_det_step == 0) then
                full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_x.dat"

#ifdef USE_MPI
                call gather_ranks_metadata(&
                    detectors(i), myrank, ranks_counts, ranks_displs,&
                    data_row, data_row_loc, data_row_size) ! TODO CHECK
#endif

#ifdef USE_MPI
                if (myrank == 0) then
#endif

                y = detectors(i)%j_min*dr - int(mpi_dims(2)*grid_Ndims(2)/2)*dr
                open(newunit=funit, file=trim(full_dirname), status='replace', &
                    action='write', iostat=ierr)

                write(funit, '("# Direction = ", A, "   Shift-Y = ", F10.3, " (nm)")') "x", y*au_to_nm
                write(funit, '(A)', advance='no') '# '

#ifdef USE_MPI
                endif
#endif

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    x    = x*au_to_nm
#ifdef USE_MPI
                    data_row_loc(n) = x
#else
                    write(funit, '(F10.3,3X)', advance='no') x
#endif
                end do

#ifdef USE_MPI
                call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
                if (myrank == 0) then
#endif

                write(funit, *)
                write(funit, '("# Time (fs)   ", A, " (", A, ")")') trim(field_name), detectors(i)%unit_ch

                close(funit)

#ifdef USE_MPI
                endif
#endif

            endif

        case (LINE_Y_DETECTOR)
            if (print_det_step == 0) then
                full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_y.dat"

#ifdef USE_MPI
                call gather_ranks_metadata(&
                    detectors(i), myrank, ranks_counts, ranks_displs,&
                    data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
                if (myrank == 0) then
#endif

                x = detectors(i)%i_min*dr - int(mpi_dims(1)*grid_Ndims(1)/2)*dr
                open(newunit=funit, file=trim(full_dirname), status='replace', &
                    action='write', iostat=ierr)

                write(funit, '("# Direction = ", A,"   Shift-X = ", F10.3, " (nm)")') "y", x*au_to_nm
                write(funit, '(A)', advance='no') '# '

#ifdef USE_MPI
                endif
#endif

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    y    = y*au_to_nm
#ifdef USE_MPI
                    data_row_loc(n) = y
#else
                    write(funit, '(F10.3,3X)', advance='no') y
#endif
                end do

#ifdef USE_MPI
                call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
                if (myrank == 0) then
#endif

                write(funit, *)
                write(funit, '("# Time (fs)   ", A, " (", A, ")")') trim(field_name), detectors(i)%unit_ch

                close(funit)

#ifdef USE_MPI
                endif
#endif

            endif
        
        case (PLANE_XY_DETECTOR)
            
#ifdef USE_MPI
            if (myrank == 0) then
#endif

            full_dirname = trim(directory) // "_" // trim(number) // &
                                "/" // trim(field_name) // "_plane_xy_" // trim(print_number) // ".dat"
           
            open(newunit=funit, file=trim(full_dirname), status='replace', &
                action='write', iostat=ierr)
            write(funit, '("# Time = ", ES18.8, " (fs)")') time*au_to_fs
            write(funit, '("# x (nm)                   y (nm)                   '&
                           // trim(field_name) // ' (' // trim(detectors(i)%unit_ch) // ')")')
        
            close(funit)
#ifdef USE_MPI
            endif
#endif
        end select
    end do

end subroutine write_2D_headers

!###################################################################################################
subroutine write_2D_field(detectors, mxll, n_detectors, print_det_step, time, &
                          dr, grid_Ndims, mpi_dims, mpi_coords, myrank)

    type(TDetector)     , intent(in)    :: detectors(n_detectors)
    class(TMxll_2D)     , intent(in)    :: mxll
    integer             , intent(in)    :: n_detectors
    integer             , intent(in)    :: print_det_step
    integer             , intent(in)    :: myrank
    integer             , intent(in)    :: grid_Ndims(3)
    integer             , intent(in)    :: mpi_dims(3)
    integer             , intent(in)    :: mpi_coords(3)
    real(dp)            , intent(in)    :: dr
    real(dp)            , intent(in)    :: time

    integer  :: n
    integer  :: i
    integer  :: s
    integer  :: i_ndx, j_ndx
    integer  :: nx, ny
    integer  :: nx_tot, ny_tot
    real(dp) :: x, y

    character(len=20) :: directory = "./output_detector"
    character(len=20) :: number
    character(len=20) :: print_number
    character(len=4)  :: field_name
    character(len=99) :: full_dirname
    integer           :: ierr, funit


#ifdef USE_MPI
    integer :: nprocs_mpi

    real(dp)            , allocatable :: data_row(:)        ! row to append to line detector file, can either be a x, y, z detector data it is just a buffer.
    real(dp)            , allocatable :: data_row_loc(:)    ! local data row for each rank
    integer             , allocatable :: ranks_counts(:)    ! number of data points per rank
    integer             , allocatable :: ranks_displs(:)    ! displacements for the data points per rank
    integer                           :: data_row_size      ! total size of the row_data array, which is the sum of ranks_counts

    ! plane detector buffers
    integer             , allocatable :: ig_loc(:), jg_loc(:)   ! Local indices (in the global grid) for plane detector
#endif

    nx = grid_Ndims(1)
    ny = grid_Ndims(2)

    nx_tot = grid_Ndims(1)*mpi_dims(1)
    ny_tot = grid_Ndims(2)*mpi_dims(2)

#ifdef USE_MPI
    nprocs_mpi = mpi_dims(1)*mpi_dims(2)*mpi_dims(3)
    allocate(ranks_counts(nprocs_mpi), ranks_displs(nprocs_mpi))
#endif

    do i = 1, n_detectors

        write(number, '(I7.7)') i
        write(print_number, '(I9.9)') print_det_step


        select case(detectors(i)%detector_type)

        case (POINT_DETECTOR)

            if (detectors(i)%detect_rank) then

                full_dirname = trim(directory) // "_" // trim(number) // "/point.dat"
                
                open(newunit=funit, file=trim(full_dirname), status='old', &
                action='write', position='append', iostat=ierr)
                
                i_ndx = detectors(i)%indx_list(1,1)
                j_ndx = detectors(i)%indx_list(1,2)

                select case (detectors(i)%field)
                
                case (Ex_FIELD)
                    
                    write(funit, *) time*au_to_fs, 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E

                case (Ey_FIELD)

                    write(funit, *) time*au_to_fs, 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E

                case (Ez_FIELD)
                    
                    write(funit, *) time*au_to_fs, mxll%Ez(i_ndx,j_ndx) * au_to_E

                case (Hx_FIELD)
                    
                    write(funit, *) time*au_to_fs, 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
                
                case (Hy_FIELD)

                    write(funit, *) time*au_to_fs, 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
                
                case (Hz_FIELD)

                    write(funit, *) time*au_to_fs, 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
                
                end select

                close(funit)
            endif

        case (LINE_X_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_x.dat"
            
#ifdef USE_MPI
            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif
            open(newunit=funit, file=trim(full_dirname), status='old', &
                    action='write', position='append', iostat=ierr)

            
            write(funit, '(ES0.16,3X)', advance='no') time*au_to_fs

#ifdef USE_MPI
            endif
#endif

            select case (detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)
                
                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                    data_row_loc(n) = mxll%Ez(i_ndx,j_ndx) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') mxll%Ez(i_ndx,j_ndx) * au_to_E
#endif
                end do
    
            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
#endif
                end do
    
            end select


#ifdef USE_MPI
            call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, fmt='(ES0.16,3X)')
            if (myrank == 0) then
#endif

            write(funit, *)
            close(funit)

#ifdef USE_MPI
            endif
#endif 

        case (LINE_Y_DETECTOR)

                field_name = detectors(i)%f_ch
                full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_y.dat"

#ifdef USE_MPI
                call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif
                open(newunit=funit, file=trim(full_dirname), status='old', &
                        action='write', position='append', iostat=ierr)

                write(funit, '(ES0.16,3X)', advance='no') time*au_to_fs

#ifdef USE_MPI
            endif
#endif

                select case (detectors(i)%field)

                case (Ex_FIELD)

                    do n = 1, detectors(i)%nd
                        i_ndx = detectors(i)%indx_list(n,1)
                        j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                        data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E
#else
                        write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E
#endif
                    end do

                case (Ey_FIELD)

                    do n = 1, detectors(i)%nd
                        i_ndx = detectors(i)%indx_list(n,1)
                        j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                        data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E
#else
                        write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E
#endif
                    end do

                case (Ez_FIELD)

                    do n = 1, detectors(i)%nd
                        i_ndx = detectors(i)%indx_list(n,1)
                        j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                        data_row_loc(n) = mxll%Ez(i_ndx,j_ndx) * au_to_E
#else
                        write(funit, '(ES0.16,3X)', advance='no') mxll%Ez(i_ndx,j_ndx) * au_to_E
#endif
                    end do

                case (Hx_FIELD)

                    do n = 1, detectors(i)%nd
                        i_ndx = detectors(i)%indx_list(n,1)
                        j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                        data_row_loc(n) = 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
#else
                        write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
#endif
                    end do

                case (Hy_FIELD)

                    do n = 1, detectors(i)%nd
                        i_ndx = detectors(i)%indx_list(n,1)
                        j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                        data_row_loc(n) = 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
#else
                        write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
#endif
                    end do

                case (Hz_FIELD)

                    do n = 1, detectors(i)%nd
                        i_ndx = detectors(i)%indx_list(n,1)
                        j_ndx = detectors(i)%indx_list(n,2)
#ifdef USE_MPI
                        data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
#else
                        write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
#endif
                    end do

                end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, fmt='(ES0.16,3X)')
            if (myrank == 0) then
#endif

                write(funit, *)
                close(funit)

#ifdef USE_MPI
            endif
#endif

        case (PLANE_XY_DETECTOR)

            field_name = detectors(i)%f_ch

            full_dirname = trim(directory) // "_" // trim(number) // &
                            "/" // trim(field_name) // "_plane_xy_" // trim(print_number) // ".dat"

#ifdef USE_MPI
            ! Each rank computes its local values and then passes it to the root rank (rank 0) to write to the file
            
            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                data_row, data_row_loc, data_row_size)

            if (allocated(ig_loc)) deallocate(ig_loc)
            if (allocated(jg_loc)) deallocate(jg_loc)
            allocate(ig_loc(detectors(i)%nd), jg_loc(detectors(i)%nd))
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            open(newunit=funit, file=trim(full_dirname), status='old', &
                        action='write', position='append', iostat=ierr)

#ifdef USE_MPI
            endif
#endif

            select case (detectors(i)%field)
            case (Ex_FIELD)
                
                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm

#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E
#else
                    write(funit, *) x , y, 0.5*(mxll%Ex(i_ndx-1,j_ndx)+mxll%Ex(i_ndx,j_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm

#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E
#else
                    write(funit, *) x , y, 0.5*(mxll%Ey(i_ndx,j_ndx-1)+mxll%Ey(i_ndx,j_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)
                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)

                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = mxll%Ez(i_ndx,j_ndx) * au_to_E
#else
                    write(funit, *) x , y, mxll%Ez(i_ndx,j_ndx) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
#else
                    write(funit, *) x , y, 0.5*(mxll%Hx(i_ndx,j_ndx) + mxll%Hx(i_ndx,j_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
#else
                    write(funit, *) x , y, 0.5*(mxll%Hy(i_ndx,j_ndx) + mxll%Hy(i_ndx-1,j_ndx)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
#else
                    write(funit, *) x , y, 0.25*(mxll%Hz(i_ndx,j_ndx) + mxll%Hz(i_ndx-1,j_ndx-1) +&
                                                mxll%Hz(i_ndx-1,j_ndx) + mxll%Hz(i_ndx,j_ndx-1)) * au_to_H
#endif
                end do
                
            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_plane(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, ig_loc, jg_loc, nx_tot, ny_tot, dr)
            if (myrank == 0) then
#endif
            close(funit)
            
#ifdef USE_MPI
            endif
#endif

        end select ! ---- detectors type

    end do ! ---- detectors loop

end subroutine write_2D_field
!###################################################################################################

subroutine write_3D_headers(detectors, n_detectors, print_det_step, time, &
                            dr, grid_Ndims, mpi_dims, mpi_coords, myrank)

    type(TDetector) , intent(in) :: detectors(n_detectors)
    integer         , intent(in) :: n_detectors
    integer         , intent(in) :: myrank
    integer         , intent(in) :: grid_Ndims(3)
    integer         , intent(in) :: mpi_dims(3)
    integer         , intent(in) :: mpi_coords(3)
    integer         , intent(in) :: print_det_step
    real(dp)        , intent(in) :: dr
    real(dp)        , intent(in) :: time

    integer  :: n
    integer  :: i
    integer  :: i_ndx, j_ndx, k_ndx
    integer  :: nx, ny, nz
    integer  :: nx_tot, ny_tot, nz_tot
    real(dp) :: x, y, z
    real(dp) :: coor_val1, coor_val2

    character(len=20) :: directory = "./output_detector"
    character(len=20) :: number
    character(len=20) :: print_number
    character(len=2)  :: field_name
    character(len=1)  :: coor_head1
    character(len=1)  :: coor_head2
    character(len=1)  :: coor_write1
    character(len=1)  :: coor_write2
    character(len=99) :: full_dirname
    integer           :: ierr, funit

#ifdef USE_MPI
    integer :: nprocs_mpi

    real(dp)        , allocatable :: data_row(:)        ! row to append to line detector file, can either be a x, y, z detector data it is just a buffer.
    real(dp)        , allocatable :: data_row_loc(:)    ! local data for each rank
    integer         , allocatable :: ranks_counts(:)    ! number of data points per rank
    integer         , allocatable :: ranks_displs(:)    ! displacements for the data points per rank
    integer                       :: data_row_size      ! total size of the data_row array, which is the sum of ranks_counts
#endif

#ifdef USE_MPI
    nprocs_mpi = mpi_dims(1)*mpi_dims(2)*mpi_dims(3)
    allocate(ranks_counts(nprocs_mpi), ranks_displs(nprocs_mpi))
#endif

    nx = grid_Ndims(1)
    ny = grid_Ndims(2)
    nz = grid_Ndims(3)

    nx_tot = grid_Ndims(1)*mpi_dims(1)
    ny_tot = grid_Ndims(2)*mpi_dims(2)
    nz_tot = grid_Ndims(3)*mpi_dims(3)

    do i = 1, n_detectors

        field_name = detectors(i)%f_ch
        write(number, '(I7.7)') i
        write(print_number, '(I9.9)') print_det_step

        select case(detectors(i)%detector_type)
        case (LINE_X_DETECTOR)
            if (print_det_step == 0) then
                full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_x.dat"

#ifdef USE_MPI
                call gather_ranks_metadata(&
                    detectors(i), myrank, ranks_counts, ranks_displs,&
                    data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
                if (myrank == 0) then
#endif

                y = detectors(i)%j_min*dr - int(mpi_dims(2)*grid_Ndims(2)/2)*dr
                z = detectors(i)%k_min*dr - int(mpi_dims(3)*grid_Ndims(3)/2)*dr
                open(newunit=funit, file=trim(full_dirname), status='replace', &
                    action='write', iostat=ierr)

                write(funit, '("# Direction = ", A, "   Shift-Y = ", F10.3, " (nm)", "   Shift-Z = ", F10.3, " (nm)")') "x", &
                      y*au_to_nm, z*au_to_nm
                write(funit, '(A)', advance='no') '# '

#ifdef USE_MPI
                endif
#endif

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    x    = x*au_to_nm
#ifdef USE_MPI
                    data_row_loc(n) = x
#else
                    write(funit, '(F10.3,3X)', advance='no') x
#endif
                end do

#ifdef USE_MPI
                call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
                if (myrank == 0) then
#endif

                write(funit, *)

                write(funit, '("# Time (fs)   ", A, " (", A, ")")') trim(field_name), detectors(i)%unit_ch

                close(funit)

#ifdef USE_MPI
                endif
#endif

            endif

        case (LINE_Y_DETECTOR)
            if (print_det_step == 0) then
                full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_y.dat"

#ifdef USE_MPI
                call gather_ranks_metadata(&
                    detectors(i), myrank, ranks_counts, ranks_displs,&
                    data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
                if (myrank == 0) then
#endif

                x = detectors(i)%i_min*dr - int(mpi_dims(1)*grid_Ndims(1)/2)*dr
                z = detectors(i)%k_min*dr - int(mpi_dims(3)*grid_Ndims(3)/2)*dr
                open(newunit=funit, file=trim(full_dirname), status='replace', &
                    action='write', iostat=ierr)

                write(funit, '("# Direction = ", A, "   Shift-X = ", F10.3, " (nm)", "   Shift-Z = ", F10.3, " (nm)")') "y", &
                      x*au_to_nm, z*au_to_nm
                write(funit, '(A)', advance='no') '# '

#ifdef USE_MPI
                endif
#endif

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    y    = y*au_to_nm
#ifdef USE_MPI
                    data_row_loc(n) = y
#else
                    write(funit, '(F10.3,3X)', advance='no') y
#endif
                end do

#ifdef USE_MPI
                call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
                if (myrank == 0) then
#endif

                write(funit, *)
                write(funit, '("# Time (fs)   ", A, " (", A, ")")') trim(field_name), detectors(i)%unit_ch
                
                close(funit)

#ifdef USE_MPI
                endif
#endif

            endif

        case (LINE_Z_DETECTOR)
            if (print_det_step == 0) then
                full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_z.dat"

#ifdef USE_MPI
                call gather_ranks_metadata(&
                    detectors(i), myrank, ranks_counts, ranks_displs,&
                    data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
                if (myrank == 0) then
#endif

                x = detectors(i)%i_min*dr - int(mpi_dims(1)*grid_Ndims(1)/2)*dr
                y = detectors(i)%j_min*dr - int(mpi_dims(2)*grid_Ndims(2)/2)*dr
                open(newunit=funit, file=trim(full_dirname), status='replace', &
                    action='write', iostat=ierr)

                write(funit, '("# Direction = ", A, "   Shift-X = ", F10.3, " (nm)", "   Shift-Y = ", F10.3, " (nm)")') "z", &
                      x*au_to_nm, y*au_to_nm
                write(funit, '(A)', advance='no') '# '

#ifdef USE_MPI
                endif
#endif

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    z    = z*au_to_nm
#ifdef USE_MPI
                    data_row_loc(n) = z
#else
                    write(funit, '(F10.3,3X)', advance='no') z
#endif
                end do

#ifdef USE_MPI
                call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
                if (myrank == 0) then
#endif

                write(funit, *)
                write(funit, '("# Time (fs)   ", A, " (", A, ")")') trim(field_name), detectors(i)%unit_ch

                close(funit)

#ifdef USE_MPI
                endif
#endif

            endif

        case (PLANE_XY_DETECTOR, PLANE_YZ_DETECTOR, PLANE_ZX_DETECTOR)

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            if (detectors(i)%detector_type == PLANE_XY_DETECTOR) then
                coor_head1 = "z"
                coor_write1 = "x" ; coor_write2 = "y"
                coor_val1 = (detectors(i)%k_min*dr - int(mpi_dims(3)*grid_Ndims(3)/2)*dr)*au_to_nm
            else if (detectors(i)%detector_type == PLANE_YZ_DETECTOR) then
                coor_head1 = "x"
                coor_write1 = "y" ; coor_write2 = "z"
                coor_val1 = (detectors(i)%i_min*dr - int(mpi_dims(1)*grid_Ndims(1)/2)*dr)*au_to_nm
            else if (detectors(i)%detector_type == PLANE_ZX_DETECTOR) then
                coor_head1 = "y"
                coor_write1 = "z" ; coor_write2 = "x"
                coor_val1 = (detectors(i)%j_min*dr - int(mpi_dims(2)*grid_Ndims(2)/2)*dr)*au_to_nm
            end if

            full_dirname = trim(directory) // "_" // trim(number) // &
                                "/" // trim(field_name) // "_plane_" // trim(print_number) // ".dat"

            open(newunit=funit, file=trim(full_dirname), status='replace', &
                action='write', iostat=ierr)
            write(funit, '("# Time = ", ES18.8, " (fs), ' // trim(coor_head1) // ' = ", F12.6, " (nm)")') time*au_to_fs, coor_val1
            write(funit, '("# ' // trim(coor_write1) // ' (nm)                   ' &
                           // trim(coor_write2) // ' (nm)                   ' &
                           // trim(field_name) // ' (' // trim(detectors(i)%unit_ch) // ')")')

            close(funit)
#ifdef USE_MPI
            endif
#endif

        case (VOLUME_DETECTOR)

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            full_dirname = trim(directory) // "_" // trim(number) // &
                                "/" // trim(field_name) // "_volume_" // trim(print_number) // ".dat"

            open(newunit=funit, file=trim(full_dirname), status='replace', &
                action='write', iostat=ierr)
            write(funit, '("# Time = ", ES18.8, " (fs)")') time*au_to_fs
            write(funit, '("# x (nm)                   y (nm)                   z (nm)' &
                          //'                    '// trim(field_name) // ' (' // trim(detectors(i)%unit_ch) // ')")')

            close(funit)
#ifdef USE_MPI
            endif
#endif

        end select
    end do

end subroutine write_3D_headers

!###################################################################################################

subroutine write_3D_field(detectors, mxll, n_detectors, print_det_step, time, &
                          dr, grid_Ndims, mpi_dims, mpi_coords, myrank)

    type(TDetector) , intent(in) :: detectors(n_detectors)
    class(TMxll_3D) , intent(in) :: mxll
    integer         , intent(in) :: n_detectors
    integer         , intent(in) :: print_det_step
    integer         , intent(in) :: myrank
    integer         , intent(in) :: grid_Ndims(3)
    integer         , intent(in) :: mpi_dims(3)
    integer         , intent(in) :: mpi_coords(3)
    real(dp)        , intent(in) :: dr
    real(dp)        , intent(in) :: time

    integer  :: n
    integer  :: i
    integer  :: i_ndx, j_ndx, k_ndx
    integer  :: nx, ny, nz
    integer  :: nx_tot, ny_tot, nz_tot
    real(dp) :: x, y, z

    character(len=20) :: directory = "./output_detector"
    character(len=20) :: number
    character(len=20) :: print_number
    character(len=4)  :: field_name
    character(len=99) :: full_dirname
    character(len=32) :: position1, position2
    integer           :: ierr, funit

#ifdef USE_MPI
    integer :: nprocs_mpi

    real(dp)            , allocatable :: data_row(:)        ! row to append to line detector file, can either be a x, y, z detector data it is just a buffer.
    real(dp)            , allocatable :: data_row_loc(:)    ! local data row for each rank
    integer             , allocatable :: ranks_counts(:)    ! number of data points per rank
    integer             , allocatable :: ranks_displs(:)    ! displacements for the data points per rank
    integer                           :: data_row_size      ! total size of the row_data array, which is the sum of ranks_counts

    ! plane and volume detector buffers
    integer             , allocatable :: ig_loc(:), jg_loc(:), kg_loc(:)                ! Local indices (in the global grid) for plane and volume detectors
    integer             , allocatable :: ig_all(:), jg_all(:), kg_all(:)                ! Global indices gathered in rank 0 for volume detectors
    real(dp)            , allocatable :: volume_buf(:, :, :)                            ! Buffer for volume detector data in rank 0
    integer                           :: ig_min, ig_max, jg_min, jg_max, kg_min, kg_max ! Index bounds for volume detectors
    integer                           :: ii, jj, kk                                     ! Loop variables for volume detectors
#endif

    nx = grid_Ndims(1)
    ny = grid_Ndims(2)
    nz = grid_Ndims(3)

    nx_tot = grid_Ndims(1)*mpi_dims(1)
    ny_tot = grid_Ndims(2)*mpi_dims(2)
    nz_tot = grid_Ndims(3)*mpi_dims(3)

#ifdef USE_MPI
    nprocs_mpi = mpi_dims(1)*mpi_dims(2)*mpi_dims(3)
    allocate(ranks_counts(nprocs_mpi), ranks_displs(nprocs_mpi))
#endif

    do i = 1, n_detectors ! Main loop over detectors

        write(number, '(I7.7)') i
        write(print_number, '(I9.9)') print_det_step

        select case(detectors(i)%detector_type)

        case (POINT_DETECTOR)

            if (detectors(i)%detect_rank) then

                full_dirname = trim(directory) // "_" // trim(number) // "/point.dat"

                open(newunit=funit, file=trim(full_dirname), status='old', &
                    action='write', position='append', iostat=ierr)

                i_ndx = detectors(i)%indx_list(1,1)
                j_ndx = detectors(i)%indx_list(1,2)
                k_ndx = detectors(i)%indx_list(1,3)

                select case(detectors(i)%field)
                case (Ex_FIELD)

                    write(funit, *) time*au_to_fs, 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E

                case (Ey_FIELD)

                    write(funit, *) time*au_to_fs, 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E

                case (Ez_FIELD)

                    write(funit, *) time*au_to_fs, 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E

                case (Hx_FIELD)

                    write(funit, *) time*au_to_fs, 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H

                case (Hy_FIELD)

                    write(funit, *) time*au_to_fs, 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H

                case (Hz_FIELD)

                    write(funit, *) time*au_to_fs, 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H

                end select

                close(funit)
            endif

        case (LINE_X_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_x.dat"

#ifdef USE_MPI
            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif
            open(newunit=funit, file=trim(full_dirname), status='old', &
                action='write', position='append', iostat=ierr)

            write(funit, '(ES0.16,3X)', advance='no') time*au_to_fs

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)
            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)
                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, fmt='(ES0.16,3X)')
            if (myrank == 0) then
#endif

            write(funit, *)
            close(funit)

#ifdef USE_MPI
            endif
#endif

        case (LINE_Y_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_y.dat"

#ifdef USE_MPI
            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif
            open(newunit=funit, file=trim(full_dirname), status='old', &
                     action='write', position='append', iostat=ierr)

            write(funit, '(ES0.16,3X)', advance='no') time*au_to_fs

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, fmt='(ES0.16,3X)')
            if (myrank == 0) then
#endif

            write(funit, *)
            close(funit)

#ifdef USE_MPI
            endif
#endif

        case (LINE_Z_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // "/" // trim(field_name) // "_line_z.dat"

#ifdef USE_MPI
            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, data_row, data_row_loc, data_row_size)
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif
            open(newunit=funit, file=trim(full_dirname), status='old', &
                     action='write', position='append', iostat=ierr)

            write(funit, '(ES0.16,3X)', advance='no') time*au_to_fs

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
#ifdef USE_MPI
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#else
                    write(funit, '(ES0.16,3X)', advance='no') 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_line(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, fmt='(ES0.16,3X)')
            if (myrank == 0) then
#endif

            write(funit, *)
            close(funit)

#ifdef USE_MPI
            endif
#endif

        case (PLANE_XY_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // &
                               "/" // trim(field_name) // "_plane_" // trim(print_number) // ".dat"

#ifdef USE_MPI
            ! Each rank computes its local values and then passes it to the root rank (rank 0) to write to the file

            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                data_row, data_row_loc, data_row_size)

            if (allocated(ig_loc)) deallocate(ig_loc)
            if (allocated(jg_loc)) deallocate(jg_loc)
            allocate(ig_loc(detectors(i)%nd), jg_loc(detectors(i)%nd))
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            open(newunit=funit, file=trim(full_dirname), status='old', &
                action='write', position='append', iostat=ierr)

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) x , y, 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) x , y, 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) x , y, 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, *) x , y, 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, *) x , y, 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#else
                    write(funit, *) x , y, 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_plane(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, ig_loc, jg_loc, nx_tot, ny_tot, dr)
            if (myrank == 0) then
#endif

            close(funit)

#ifdef USE_MPI
            endif
#endif

        case (PLANE_YZ_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // &
                               "/" // trim(field_name) // "_plane_" // trim(print_number) // ".dat"

#ifdef USE_MPI
            ! Each rank computes its local values and then passes it to the root rank (rank 0) to write to the file

            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                data_row, data_row_loc, data_row_size)

            if (allocated(jg_loc)) deallocate(jg_loc)
            if (allocated(kg_loc)) deallocate(kg_loc)
            allocate(jg_loc(detectors(i)%nd), kg_loc(detectors(i)%nd))
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            open(newunit=funit, file=trim(full_dirname), status='old', &
                action='write', position='append', iostat=ierr)

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) y , z, 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) y , z, 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else 
                    write(funit, *) y , z, 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, *) y , z, 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, *) y , z, 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#else
                    write(funit, *) y , z, 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_plane(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, jg_loc, kg_loc, ny_tot, nz_tot, dr)
            if (myrank == 0) then
#endif
            close(funit)

#ifdef USE_MPI
            endif
#endif

        case (PLANE_ZX_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // &
                               "/" // trim(field_name) // "_plane_" // trim(print_number) // ".dat"

#ifdef USE_MPI
            ! Each rank computes its local values and then passes it to the root rank (rank 0) to write to the file

            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                data_row, data_row_loc, data_row_size)

            if (allocated(ig_loc)) deallocate(ig_loc)
            if (allocated(kg_loc)) deallocate(kg_loc)
            allocate(ig_loc(detectors(i)%nd), kg_loc(detectors(i)%nd))
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            open(newunit=funit, file=trim(full_dirname), status='old', &
                action='write', position='append', iostat=ierr)

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) z , x, 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) z , x, 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) z , x, 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, *) z , x, 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, *) z , x, 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx-1,j_ndx-1,k_ndx) + mxll%Hz(i_ndx,j_ndx-1,k_ndx) +&
                                                mxll%Hz(i_ndx-1,j_ndx,k_ndx) + mxll%Hz(i_ndx,j_ndx,k_ndx)) * au_to_H
#else
                    write(funit, *) z , x, 0.25*(mxll%Hz(i_ndx-1,j_ndx-1,k_ndx) + mxll%Hz(i_ndx,j_ndx-1,k_ndx) +&
                                                mxll%Hz(i_ndx-1,j_ndx,k_ndx) + mxll%Hz(i_ndx,j_ndx,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call gather_ranks_data_and_write_plane(funit, detectors(i), myrank, ranks_counts, ranks_displs, &
                    data_row, data_row_loc, data_row_size, ig_loc, kg_loc, nx_tot, nz_tot, dr, swap_ab=.true.)
            if (myrank == 0) then
#endif

            close(funit)

#ifdef USE_MPI
            endif
#endif

        case (VOLUME_DETECTOR)

            field_name = detectors(i)%f_ch
            full_dirname = trim(directory) // "_" // trim(number) // &
                            "/" // trim(field_name) // "_volume_" // trim(print_number) // ".dat"

#ifdef USE_MPI
            ! Each rank computes its local values and then passes it to the root rank (rank 0) to write to the file

            call gather_ranks_metadata(detectors(i), myrank, ranks_counts, ranks_displs, &
                data_row, data_row_loc, data_row_size)

            if (allocated(ig_loc)) deallocate(ig_loc)
            if (allocated(jg_loc)) deallocate(jg_loc)
            if (allocated(kg_loc)) deallocate(kg_loc)
            allocate(ig_loc(detectors(i)%nd), jg_loc(detectors(i)%nd), kg_loc(detectors(i)%nd))

            if (allocated(ig_all))   deallocate(ig_all)
            if (allocated(jg_all))   deallocate(jg_all)
            if (allocated(kg_all))   deallocate(kg_all)
            allocate(ig_all(data_row_size), jg_all(data_row_size), kg_all(data_row_size))
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif

            open(newunit=funit, file=trim(full_dirname), status='old', &
                action='write', position='append', iostat=ierr)

#ifdef USE_MPI
            endif
#endif

            select case(detectors(i)%field)

            case (Ex_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) x , y, z, 0.5*(mxll%Ex(i_ndx-1,j_ndx,k_ndx)+mxll%Ex(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ey_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) x , y, z, 0.5*(mxll%Ey(i_ndx,j_ndx-1,k_ndx)+mxll%Ey(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Ez_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#else
                    write(funit, *) x , y, z, 0.5*(mxll%Ez(i_ndx,j_ndx,k_ndx-1)+mxll%Ez(i_ndx,j_ndx,k_ndx)) * au_to_E
#endif
                end do

            case (Hx_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#else
                    write(funit, *) x , y, z, 0.25*(mxll%Hx(i_ndx,j_ndx-1,k_ndx) + mxll%Hx(i_ndx,j_ndx,k_ndx) + &
                                                mxll%Hx(i_ndx,j_ndx,k_ndx-1) + mxll%Hx(i_ndx,j_ndx-1,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hy_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#else
                    write(funit, *) x , y, z, 0.25*(mxll%Hy(i_ndx-1,j_ndx,k_ndx) + mxll%Hy(i_ndx,j_ndx,k_ndx) +&
                                                mxll%Hy(i_ndx,j_ndx,k_ndx-1) + mxll%Hy(i_ndx-1,j_ndx,k_ndx-1)) * au_to_H
#endif
                end do

            case (Hz_FIELD)

                do n = 1, detectors(i)%nd
                    i_ndx = detectors(i)%indx_list(n,1)
                    j_ndx = detectors(i)%indx_list(n,2)
                    k_ndx = detectors(i)%indx_list(n,3)
                    x    = (i_ndx+nx*mpi_coords(1))*dr - int(nx_tot/2)*dr
                    y    = (j_ndx+ny*mpi_coords(2))*dr - int(ny_tot/2)*dr
                    z    = (k_ndx+nz*mpi_coords(3))*dr - int(nz_tot/2)*dr
                    x    = x*au_to_nm
                    y    = y*au_to_nm
                    z    = z*au_to_nm
#ifdef USE_MPI
                    ig_loc(n) = i_ndx + nx*mpi_coords(1)
                    jg_loc(n) = j_ndx + ny*mpi_coords(2)
                    kg_loc(n) = k_ndx + nz*mpi_coords(3)
                    data_row_loc(n) = 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#else
                    write(funit, *) x , y, z, 0.25*(mxll%Hz(i_ndx,j_ndx,k_ndx) + mxll%Hz(i_ndx-1,j_ndx,k_ndx) + &
                                                mxll%Hz(i_ndx,j_ndx-1,k_ndx) + mxll%Hz(i_ndx-1,j_ndx-1,k_ndx)) * au_to_H
#endif
                end do

            end select

#ifdef USE_MPI
            call MPI_Gatherv(data_row_loc, detectors(i)%nd, MPI_DOUBLE_PRECISION, &
                             data_row, ranks_counts, ranks_displs, MPI_DOUBLE_PRECISION, &
                             0, MPI_COMM_WORLD, ierr)
            call MPI_Gatherv(ig_loc, detectors(i)%nd, MPI_INTEGER, &
                             ig_all, ranks_counts, ranks_displs, MPI_INTEGER, &
                             0, MPI_COMM_WORLD, ierr)
            call MPI_Gatherv(jg_loc, detectors(i)%nd, MPI_INTEGER, &
                             jg_all, ranks_counts, ranks_displs, MPI_INTEGER, &
                             0, MPI_COMM_WORLD, ierr)
            call MPI_Gatherv(kg_loc, detectors(i)%nd, MPI_INTEGER, &
                             kg_all, ranks_counts, ranks_displs, MPI_INTEGER, &
                             0, MPI_COMM_WORLD, ierr)

            if (myrank == 0 .and. data_row_size > 0) then

                ig_min = minval(ig_all); ig_max = maxval(ig_all)
                jg_min = minval(jg_all); jg_max = maxval(jg_all)
                kg_min = minval(kg_all); kg_max = maxval(kg_all)

                if (allocated(volume_buf)) deallocate(volume_buf)
                allocate(volume_buf(ig_min:ig_max, jg_min:jg_max, kg_min:kg_max))
                volume_buf = 0.0_dp

                do n = 1, data_row_size
                    volume_buf(ig_all(n), jg_all(n), kg_all(n)) = data_row(n)
                end do

                do kk = kg_min, kg_max
                    z = (kk*dr - int(nz_tot/2)*dr)*au_to_nm
                    do jj = jg_min, jg_max
                        y = (jj*dr - int(ny_tot/2)*dr)*au_to_nm
                        do ii = ig_min, ig_max
                            x = (ii*dr - int(nx_tot/2)*dr)*au_to_nm
                            write(funit, *) x, y, z, volume_buf(ii, jj, kk)
                        end do
                    end do
                end do
            endif
#endif

#ifdef USE_MPI
            if (myrank == 0) then
#endif
            close(funit)

#ifdef USE_MPI
            endif
#endif

        end select ! ---- detectors type

    end do ! ---- detectors loop

end subroutine write_3D_field

!###################################################################################################

end module write_fields_subs_mod