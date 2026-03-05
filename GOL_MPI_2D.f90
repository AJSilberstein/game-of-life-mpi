program GOL_MPI_2D
    use mpi
    implicit none

    integer, parameter :: max_gens = 81
    integer :: grid_rows, grid_cols
    integer :: procs_row, procs_col, total_procs
    integer :: local_rows, local_cols
    integer :: i, j, gen, temp_i, temp_j, alive_sum, status, row_idx, col_idx
    integer :: proc_idx
    integer, allocatable :: full_grid(:,:), local_grid(:,:,:), temp_grid(:,:), next_grid(:,:)
    integer, allocatable :: global_gens(:,:,:)
    integer, allocatable :: local_flat(:), global_flat(:)
    integer, dimension(3,3) :: neighbor_cell
    
    integer :: subarray_type
    integer :: rank, comm_size, ierr, dest_rank
    integer :: neighbors(8)
    integer :: my_row, my_col
    
    character(len=20) :: filename
    integer :: file_unit, io_status
    integer :: grid_dims(2)

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, comm_size, ierr)

    total_procs = comm_size
    filename = 'input.txt'
    file_unit = 10

    !read from input.txt
    if (rank == 0) then
        open(unit=file_unit, file=filename, status='old', action='read', iostat=io_status)
        if (io_status /= 0) then
            print *, "Error opening input file"
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        endif

        read(file_unit, *) grid_dims(1), grid_dims(2)
        grid_rows = grid_dims(1)
        grid_cols = grid_dims(2)

        allocate(full_grid(grid_rows, grid_cols))
        do i = 1, grid_rows
            read(file_unit, *) (full_grid(i,j), j=1, grid_cols)
        end do
        close(file_unit)
    end if

    !send ICs (dims)
    call MPI_Bcast(grid_dims, 2, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    grid_rows = grid_dims(1)
    grid_cols = grid_dims(2)

    !get proc layout
    procs_row = int(sqrt(real(total_procs)))
    do while (mod(total_procs, procs_row) /= 0)
        procs_row = procs_row - 1
    end do
    procs_col = total_procs / procs_row

    !makeing sure divisibility is correct
    if (mod(grid_rows, procs_row) /= 0 .or. mod(grid_cols, procs_col) /= 0) then
        if (rank == 0) then
            print *, "Error: grid_rows must be divisible by", procs_row
            print *, "       grid_cols must be divisible by", procs_col
        end if
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if

    !local grid sizes
    local_rows = grid_rows / procs_row
    local_cols = grid_cols / procs_col

    !allocate arrays after sizes are known
    allocate(local_grid(local_rows, local_cols, max_gens))
    allocate(temp_grid(local_rows + 2, local_cols + 2))


    !check if domain size and number of processors is valid
    if (rank == 0) then
        !check grid size vs num proc
        call check_valid(comm_size, grid_rows, grid_cols)
    else
        allocate(full_grid(grid_rows, grid_cols))
    end if

    !actual grid data broadcast
    call MPI_Bcast(full_grid, grid_rows * grid_cols, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_Barrier(MPI_COMM_WORLD, ierr)

    !processor grid position and neighbors
    my_row = rank / procs_col
    my_col = mod(rank, procs_col)

    neighbors(1) = mod(my_row-1+procs_row,procs_row)*procs_col + mod(my_col-1+procs_col,procs_col)
    neighbors(2) = mod(my_row-1+procs_row,procs_row)*procs_col + my_col
    neighbors(3) = mod(my_row-1+procs_row,procs_row)*procs_col + mod(my_col+1,procs_col)
    neighbors(4) = my_row*procs_col + mod(my_col+1,procs_col)
    neighbors(5) = mod(my_row+1,procs_row)*procs_col + mod(my_col+1,procs_col)
    neighbors(6) = mod(my_row+1,procs_row)*procs_col + my_col
    neighbors(7) = mod(my_row+1,procs_row)*procs_col + mod(my_col-1+procs_col,procs_col)
    neighbors(8) = my_row*procs_col + mod(my_col-1+procs_col,procs_col)

    write(*,'(A,I0,A,2(I0,1x),A,8(I0,1x))') 'Rank ', rank, ' at (', my_row, my_col, ') neighbors: ', (neighbors(i), i=1,8)
    call MPI_Barrier(MPI_COMM_WORLD, ierr)

    !manually extract and distribute grid data
    call distribute_grid(full_grid, local_grid(:,:,1), grid_rows, grid_cols, &
                        local_rows, local_cols, my_row, my_col, rank)

    if (rank == 1) then
        print *, "Processor 0 local grid:"
        do i = 1, local_rows
            write(*,'(100I1)', advance='no') local_grid(i, 1:local_cols, 1)
            print *
        end do
    end if

    temp_grid = 0

    !time stepping loop, (next generation)
    do gen=2, max_gens
        temp_grid(2:local_rows+1, 2:local_cols+1) = local_grid(:,:,gen-1)

        call exchange_boundaries(temp_grid, local_rows, local_cols, neighbors, rank)

        allocate(next_grid(local_rows+2, local_cols+2))
        call update_grid(temp_grid, next_grid, neighbor_cell, local_rows+2, local_cols+2)
        
        !get local grid without halos
        local_grid(:,:,gen) = next_grid(2:local_rows+1, 2:local_cols+1)
        deallocate(next_grid)
    enddo

    call MPI_Barrier(MPI_COMM_WORLD, ierr)

    !results back to rank 0
    call gather_results(local_grid, global_gens, local_rows, local_cols, &
                       grid_rows, grid_cols, max_gens, procs_row, procs_col, rank, total_procs)

    !print results on rank 0
    if (rank == 0) then
        do gen=1, max_gens
            print *, "Generation: ", gen
            call draw_grid(global_gens(:,:, gen), grid_rows, grid_cols)
        enddo
    end if

    call MPI_Finalize(ierr)

contains 

!check if domain size and number of processors is valid
subroutine check_valid(comm_size, grid_rows, grid_cols)
    implicit none
    integer, intent(in) :: comm_size, grid_rows, grid_cols
    logical :: is_valid

    !check if the number of processors divides the grid evenly
    is_valid = (mod(grid_rows, comm_size) == 0) .and. (mod(grid_cols, comm_size) == 0)

    if (is_valid .eqv. .false.) then
        print *, "ERROR: NUMBER OF PROCESSORS MUST DIVIDE DOMAIN INTO EQUAL PARTS."
        print *, "Num Processors: ", comm_size, " Grid Rows: ", grid_rows, " Grid Cols: ", grid_cols
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if
end subroutine check_valid

!distribute to processors
subroutine distribute_grid(full_grid, local_grid, grid_rows, grid_cols, &
                          local_rows, local_cols, my_row, my_col, rank)
    implicit none
    integer, intent(in) :: grid_rows, grid_cols, local_rows, local_cols, my_row, my_col, rank
    integer, intent(in) :: full_grid(grid_rows, grid_cols)
    integer, intent(out) :: local_grid(local_rows, local_cols)
    integer :: start_row, start_col, i, j

    start_row = my_row * local_rows + 1
    start_col = my_col * local_cols + 1

    do i = 1, local_rows
        do j = 1, local_cols
            local_grid(i, j) = full_grid(start_row + i - 1, start_col + j - 1)
        end do
    end do
end subroutine distribute_grid

!exchange boundary data with neighbors
subroutine exchange_boundaries(temp_grid, local_rows, local_cols, neighbors, rank)
    implicit none
    integer, intent(in) :: local_rows, local_cols, rank
    integer, intent(in) :: neighbors(8)
    integer, intent(inout) :: temp_grid(local_rows+2, local_cols+2)

    !left right
    call MPI_Sendrecv(temp_grid(2:local_rows+1,2), local_rows, MPI_INTEGER, neighbors(8), 0, &
                      temp_grid(2:local_rows+1,local_cols+2), local_rows, MPI_INTEGER, neighbors(4), 0, &
                      MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    !right left
    call MPI_Sendrecv(temp_grid(2:local_rows+1,local_cols+1), local_rows, MPI_INTEGER, neighbors(4), 1, &
                      temp_grid(2:local_rows+1,1), local_rows, MPI_INTEGER, neighbors(8), 1, &
                      MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    !top bottom
    call MPI_Sendrecv(temp_grid(2, 2:local_cols+1), local_cols, MPI_INTEGER, neighbors(2), 0, &
                      temp_grid(local_rows+2, 2:local_cols+1), local_cols, MPI_INTEGER, neighbors(6), 0, &
                      MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    !bottom top
    call MPI_Sendrecv(temp_grid(local_rows+1, 2:local_cols+1), local_cols, MPI_INTEGER, neighbors(6), 1, &
                      temp_grid(1, 2:local_cols+1), local_cols, MPI_INTEGER, neighbors(2), 1, &
                      MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    !corners
    call MPI_Sendrecv(temp_grid(local_rows+1, local_cols+1), 1, MPI_INTEGER, neighbors(5), 0, &
                    temp_grid(1,1), 1, MPI_INTEGER, neighbors(1), 0, &
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    call MPI_Sendrecv(temp_grid(local_rows+1,2), 1, MPI_INTEGER, neighbors(7), 1, &
                    temp_grid(1,local_cols+2), 1, MPI_INTEGER, neighbors(3), 1, &
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    call MPI_Sendrecv(temp_grid(2,2), 1, MPI_INTEGER, neighbors(1), 2, &
                    temp_grid(local_rows+2,local_cols+2), 1, MPI_INTEGER, neighbors(5), 2, &
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

    call MPI_Sendrecv(temp_grid(2,local_cols+1), 1, MPI_INTEGER, neighbors(3), 3, &
                    temp_grid(local_rows+2,1), 1, MPI_INTEGER, neighbors(7), 3, &
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
end subroutine exchange_boundaries

!gather results from all processors
subroutine gather_results(local_grid, global_gens, local_rows, local_cols, &
                         grid_rows, grid_cols, max_gens, procs_row, procs_col, rank, total_procs)
    implicit none
    integer, intent(in) :: local_rows, local_cols, grid_rows, grid_cols, max_gens
    integer, intent(in) :: procs_row, procs_col, rank, total_procs
    integer, intent(in) :: local_grid(local_rows, local_cols, max_gens)
    integer, allocatable, intent(out) :: global_gens(:,:,:)
    integer, allocatable :: local_flat(:), global_flat(:)
    integer :: proc_idx, my_row, my_col, gen, i, j

    allocate(local_flat(local_rows * local_cols * max_gens))
    if (rank == 0) then
        allocate(global_flat(grid_rows * grid_cols * max_gens))
        allocate(global_gens(grid_rows, grid_cols, max_gens))
    end if

    local_flat = reshape(local_grid, [local_rows * local_cols * max_gens])

    call MPI_Gather(local_flat, size(local_flat), MPI_INTEGER, &
                    global_flat, size(local_flat), MPI_INTEGER, &
                    0, MPI_COMM_WORLD, ierr)

    if (rank == 0) then
        do proc_idx = 0, total_procs - 1
            my_row = proc_idx / procs_col
            my_col = mod(proc_idx, procs_col)

            do gen = 1, max_gens
                do i = 1, local_rows
                    do j = 1, local_cols
                        global_gens(my_row*local_rows + i, my_col*local_cols + j, gen) = &
                            global_flat((proc_idx * local_rows * local_cols * max_gens) + &
                                        (gen - 1) * local_rows * local_cols + &
                                        (j - 1) * local_rows + i)
                    end do
                end do
            end do
        end do
    end if
end subroutine gather_results

!count living
subroutine count_alive(grid, grid_rows, grid_cols, total_sum)
    implicit none
    integer :: i,j
    integer, intent(in) :: grid_rows, grid_cols
    integer, intent(in) :: grid(grid_rows, grid_cols)
    integer, intent(out) :: total_sum

    total_sum = 0
    do i=1, grid_rows
        do j=1, grid_cols
            total_sum = total_sum + grid(i,j)
        enddo
    enddo
end subroutine count_alive

!update grid with life rules
subroutine update_grid(grid, temp_grid, cell, grid_rows, grid_cols)
    implicit none
    integer :: i,j
    integer, intent(in) :: grid_rows, grid_cols
    integer, intent(in) :: grid(grid_rows, grid_cols)
    integer, intent(out) :: temp_grid(grid_rows, grid_cols), cell(3,3)

    do i=2, grid_rows-1
        do j=2, grid_cols-1
            !check neighbors at current pos
            call get_neighbors(cell, i, j, grid, grid_rows, grid_cols)

            !live or die
            call update_cell(cell, temp_grid(i,j))
        enddo
    enddo
end subroutine update_grid

!rules
subroutine update_cell(cell, status)
    implicit none
    integer :: i,j, neighbor_sum
    integer, intent(in) :: cell(3,3)
    integer, intent(out) :: status
    
    neighbor_sum = 0
    do i=1, 3
        do j=1, 3
            neighbor_sum = neighbor_sum + cell(i,j)
        enddo
    enddo

    !uncount center
    neighbor_sum = neighbor_sum - cell(2,2)

    if (neighbor_sum == 3) then
        status = 1 ! cell will be alive
    elseif (neighbor_sum == 2) then
        status = cell(2,2) ! cell remains as is
    else
        status = 0 ! cell dies!
    end if
end subroutine update_cell

!get neighbors func
subroutine get_neighbors(cell, row_idx, col_idx, grid, grid_rows, grid_cols)
    implicit none
    integer :: i, j, temp_i, temp_j
    integer, intent(in) :: grid_rows, grid_cols, row_idx, col_idx
    integer, intent(in) :: grid(grid_rows, grid_cols)
    integer, intent(out) :: cell(3,3)

    cell = 0
    do i=row_idx-1, row_idx+1
        do j=col_idx-1, col_idx+1
            !wrap around if on edge
            call get_periodic_idx(i, temp_i, grid_rows)
            call get_periodic_idx(j, temp_j, grid_cols)

            !fill neighbor with correct val
            cell(i - row_idx + 2, j - col_idx + 2) = grid(temp_i, temp_j)
        enddo
    enddo
end subroutine get_neighbors

!if idx not on grid, make it on grid
subroutine get_periodic_idx(idx, temp_idx, dim_size)
    integer, intent(in) :: idx, dim_size
    integer, intent(out) :: temp_idx

    temp_idx = mod(idx-1+dim_size, dim_size) + 1
end subroutine get_periodic_idx

!create grid
subroutine draw_grid(grid, grid_rows, grid_cols)
    integer :: i,j
    integer, intent(in) :: grid_rows, grid_cols
    integer, dimension(grid_rows,grid_cols) :: grid
    character(len=grid_cols) :: output_line

    do i=1, grid_rows
       output_line = ""
       do j=1, grid_cols
        if (grid(i,j) == 1) then
            output_line = trim(output_line)//"1"
        else
            output_line = trim(output_line)//"0"
        endif
       enddo
       print *, output_line
    enddo
end subroutine draw_grid

end program GOL_MPI_2D