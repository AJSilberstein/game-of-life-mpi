program GOL_MPI_ROW
    use mpi
    implicit none

    integer :: ierr, rank, size
    integer :: rowlen, collen, local_rowlen, base_rows, remainder
    integer :: i,j,t, timesteps
    integer, allocatable :: full_grid(:,:), local_grid(:,:), next(:,:)
    integer :: top_rank, bottom_rank, neighbors, k, row_col(2)
    integer :: row_type  ! MPI derived data type

    character(len=20) :: filename
    integer :: unit, ios
    integer, allocatable :: sendbuf(:), recvbuf(:)
    integer, allocatable :: sendcounts(:), displs(:)

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, size, ierr)

    print *, "hello from processor:", rank
    !parameters
    timesteps = 20
    filename = 'input.txt'
    unit = 10

    !read on root
    if (rank == 0) then
        open(unit=unit, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) then 
            print *, "Error opening input file"
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        endif

        read(unit, *) row_col(1), row_col(2) 
        rowlen = row_col(1)
        collen = row_col(2)

        allocate(full_grid(1:rowlen, 1:collen))
        do i = 1, rowlen
            read(unit, *) (full_grid(i,j), j=1, collen)
        end do
        close(unit)
    end if 

    call MPI_Bcast(row_col, 2, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    rowlen = row_col(1)
    collen = row_col(2)
    
    !flexible row distribution
    base_rows = rowlen / size
    remainder = mod(rowlen, size)
    if (rank < remainder) then
        local_rowlen = base_rows + 1
    else
        local_rowlen = base_rows
    endif

    !allocate with ghost
    allocate(local_grid(0:local_rowlen+1, 0:collen+1))
    allocate(next(0:local_rowlen+1, 0:collen+1))
    local_grid = 0
    next = 0

    !setup for scatterv: sendcounts and displacements
    allocate(sendcounts(0:size-1))
    allocate(displs(0:size-1))
    
    do i = 0, size-1
        if (i < remainder) then
            sendcounts(i) = (base_rows + 1) * collen
        else
            sendcounts(i) = base_rows * collen
        endif
    end do
    
    displs(0) = 0
    do i = 1, size-1
        displs(i) = displs(i-1) + sendcounts(i-1)
    end do

    !scatterv prep
    if (rank == 0) then
        allocate(sendbuf(rowlen * collen))
        k = 0
        do i = 1, rowlen
            do j = 1, collen
                k = k + 1
                sendbuf(k) = full_grid(i, j)
            end do
        end do
    endif
    
    allocate(recvbuf(local_rowlen * collen))
    call MPI_Scatterv(sendbuf, sendcounts, displs, MPI_INTEGER, &
                      recvbuf, local_rowlen * collen, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    
    !fill local grid from received data
    k = 0
    do i = 1, local_rowlen
        do j = 1, collen
            k = k + 1
            local_grid(i, j) = recvbuf(k)
        end do
    end do

    !debug
    !if (rank == 0) then
    !    do i = 1, local_rowlen
    !        write(*,'(100I1)', advance='no') local_grid(i, 1:collen)
    !        print *
    !    end do
    !endif

    !call MPI_Barrier(MPI_COMM_WORLD, ierr)

    !neighbor ranks for row communication
    top_rank = mod(rank-1+size, size)    !rank above
    bottom_rank = mod(rank+1, size)      !rank below

    call MPI_Type_vector(collen, 1, local_rowlen + 2, MPI_INTEGER, row_type, ierr)
    if (ierr /= MPI_SUCCESS) then
        print *, "YOU KEEP FUCKING UP THE VECTOR TYPE MAN", rank
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if

    call MPI_Type_commit(row_type, ierr)
    if (ierr /= MPI_SUCCESS) then
        print *, "YOU'RE GOING TO FAIL IF THIS DOESN'T WORK", rank
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if

    !call MPI_Barrier(MPI_COMM_WORLD, ierr)
    do t = 1, timesteps
        !column periodicity
        local_grid(1:local_rowlen, 0) = local_grid(1:local_rowlen, collen)
        local_grid(1:local_rowlen, collen+1) = local_grid(1:local_rowlen, 1)
        
        !exchange ghost rows using derived data type
        !top row to top neighbor, receive from bottom neighbor
        call MPI_Sendrecv(local_grid(1, 1), 1, row_type, top_rank, 0, &
                         local_grid(local_rowlen+1, 1), 1, row_type, bottom_rank, 0, &
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
        
        !bottom row to bottom neighbor, receive from top neighbor  
        call MPI_Sendrecv(local_grid(local_rowlen, 1), 1, row_type, bottom_rank, 1, &
                         local_grid(0, 1), 1, row_type, top_rank, 1, &
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)

        !corners for periodic boundary conditions
        local_grid(0, 0) = local_grid(0, collen)              ! top left corner
        local_grid(0, collen+1) = local_grid(0, 1)            ! top right corner  
        local_grid(local_rowlen+1, 0) = local_grid(local_rowlen+1, collen)  ! bottom left corner
        local_grid(local_rowlen+1, collen+1) = local_grid(local_rowlen+1, 1) ! bottom right corner
        
        !next generation
        do i = 1, local_rowlen
            do j = 1, collen
                neighbors = sum(local_grid(i-1:i+1, j-1:j+1)) - local_grid(i,j)

                if (local_grid(i,j) == 1) then
                    if (neighbors == 2 .or. neighbors == 3) then
                        next(i,j) = 1
                    else
                        next(i,j) = 0
                    endif
                else
                    if (neighbors == 3) then
                        next(i,j) = 1
                    else
                        next(i,j) = 0
                    endif
                endif
            end do
        end do

        !back to grid
        local_grid(1:local_rowlen, 1:collen) = next(1:local_rowlen, 1:collen)
    end do

    if (rank == 0) then
        print *, 'done with calculations'
    endif

    !gather to rank 0
    !clean up old buffers
    if (allocated(sendbuf)) deallocate(sendbuf)
    if (allocated(recvbuf)) deallocate(recvbuf)
    
    !prep to send buff
    allocate(sendbuf(local_rowlen * collen))
    k = 0
    do i = 1, local_rowlen
        do j = 1, collen
            k = k + 1
            sendbuf(k) = local_grid(i, j)
        end do
    end do

    !allocate receive buffer only rank 0
    if (rank == 0) then
        allocate(recvbuf(rowlen * collen))
    endif

    !gather all local grids to rank 0 using gatherv (uneven distribution)
    call MPI_Gatherv(sendbuf, local_rowlen * collen, MPI_INTEGER, &
                     recvbuf, sendcounts, displs, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    !rebuild full grid and print rank 0
    if (rank == 0) then
        if (allocated(full_grid)) deallocate(full_grid)
        allocate(full_grid(1:rowlen, 1:collen))
        
        k = 0
        do i = 1, rowlen
            do j = 1, collen
                k = k + 1
                full_grid(i, j) = recvbuf(k)
            end do
        end do

        print *, "Final full grid:"
        do i = 1, rowlen
            write(*,'(100I1)', advance='no') full_grid(i, 1:collen)
            print *
        end do
    endif
    
    !clean for derived data type
    call MPI_Type_free(row_type, ierr)
    
    !clean
    if (rank == 0 .and. allocated(full_grid)) deallocate(full_grid)
    if (allocated(sendbuf)) deallocate(sendbuf)
    if (allocated(recvbuf)) deallocate(recvbuf)
    if (allocated(local_grid)) deallocate(local_grid)
    if (allocated(next)) deallocate(next)
    if (allocated(sendcounts)) deallocate(sendcounts)
    if (allocated(displs)) deallocate(displs)
    
    call MPI_Finalize(ierr)
end program GOL_MPI_ROW