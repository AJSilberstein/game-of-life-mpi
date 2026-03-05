program GOL_MPI
    use mpi
    implicit none

    integer :: ierr, rank, size
    integer :: rowlen, collen, local_collens, base_cols, remainder
    integer :: i,j,t, timesteps
    integer, allocatable :: full_grid(:,:), local_grid(:,:), next(:,:)
    integer :: left_rank, right_rank, neighbors, k
    integer, allocatable :: sendcounts(:), displs(:), big_buff(:)

    character(len=20) :: filename
    integer :: unit, ios
    integer, allocatable :: sendbuf(:), recvbuf(:)

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, size, ierr)

    print *, "hello from processor:", rank
    !parameters
    timesteps = 20
    filename = 'input.txt'
    unit = 10

    !flexible distribution
    allocate(sendcounts(0:size-1))
    allocate(displs(0:size-1))

    !send ICs and shit in one big_buff
    allocate(big_buff(2 + size))

    !read on root and setup distribution
    if (rank == 0) then
        open(unit=unit, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) then 
            print *, "Error opening input file"
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        endif

        read(unit, *) rowlen, collen 
        
        big_buff(1) = rowlen
        big_buff(2) = collen
        
        !flexible distr
        base_cols = collen / size
        remainder = mod(collen, size)
        
        do i = 0, size-1
            if (i < remainder) then
                sendcounts(i) = (base_cols + 1) * rowlen
                big_buff(3 + i) = base_cols + 1  !col count
            else
                sendcounts(i) = base_cols * rowlen
                big_buff(3 + i) = base_cols      !col counts
            endif
        end do
        
        displs(0) = 0
        do i = 1, size-1
            displs(i) = displs(i-1) + sendcounts(i-1)
        end do

        allocate(full_grid(1:rowlen, 1:collen))
        do i = 1, rowlen
            read(unit, *) (full_grid(i,j), j=1, collen)
        end do
        close(unit)
        
        allocate(sendbuf(rowlen*collen))
        sendbuf = reshape(full_grid, (/rowlen * collen /))
    endif

    !One Bcast
    call MPI_Bcast(big_buff, 2 + size, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    
    rowlen = big_buff(1)
    collen = big_buff(2)
    
    !get sendcounts on other processors
    do i = 0, size-1
        sendcounts(i) = big_buff(3 + i) * rowlen
    end do
    
    !get displacements
    displs(0) = 0
    do i = 1, size-1
        displs(i) = displs(i-1) + sendcounts(i-1)
    end do

    !local col count
    local_collens = big_buff(3 + rank)

    !w/ ghost rows and columns
    allocate(local_grid(0:rowlen+1, 0:local_collens+1))
    allocate(next(0:rowlen+1, 0:local_collens+1))
    local_grid = 0
    next = 0

    !receive buffer
    allocate(recvbuf(rowlen*local_collens))
    
    !One scatter, scatterv because uneven distribution for flexibility
    call MPI_Scatterv(sendbuf, sendcounts, displs, MPI_INTEGER, &
                      recvbuf, rowlen*local_collens, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    !fill local grid interior, no ghost rows yet
    do j=1, local_collens
        do i =1, rowlen
            local_grid(i,j) = recvbuf((j-1)*rowlen+i)
        end do
    end do 

    left_rank = mod(rank-1+size, size) !need +size because fortran has negative remainders
    right_rank = mod(rank + 1, size)

    do t = 1, timesteps
        !row periodicity
        local_grid(0, 1:local_collens) = local_grid(rowlen, 1: local_collens)
        local_grid(rowlen+1, 1:local_collens) = local_grid(1, 1:local_collens)
        
        !exchange ghost cols w/ neighbors. send to left receive from right,
        call MPI_Sendrecv(                      &
            local_grid(1:rowlen,1), rowlen, MPI_INTEGER, left_rank, 0, &
            local_grid(1:rowlen, local_collens+1), rowlen, MPI_INTEGER, right_rank, 0, &
            MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
        !send to right receive from left
        call MPI_Sendrecv(                      &
            local_grid(1:rowlen, local_collens), rowlen, MPI_INTEGER, right_rank, 1, &
            local_grid(1:rowlen, 0), rowlen, MPI_INTEGER, left_rank, 1, &
            MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
        
        !corners
        local_grid(0,0) = local_grid(rowlen, 0) !top left corner filled in
        local_grid(rowlen+1,0) = local_grid(1,0) !bottom left corner filled in
        local_grid(0,local_collens+1) = local_grid(rowlen, local_collens+1) !top right corner filled in
        local_grid(rowlen+1, local_collens+1) = local_grid(1, local_collens+1)
        
        !compute next generation of life
        do i = 1, rowlen
            do j = 1, local_collens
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

        !copy back to grid
        local_grid(1:rowlen, 1:local_collens) = next(1:rowlen, 1:local_collens)
    end do
    
    if (rank == 0) then
        print *, 'done with calculations'
    endif
    
    !clean up old buffers
    if (allocated(sendbuf)) deallocate(sendbuf)
    if (allocated(recvbuf)) deallocate(recvbuf)
    
    !new allocate
    allocate(sendbuf(rowlen * local_collens))
    
    !prep send buffer for local grid
    k = 0
    do j = 1, local_collens
        do i = 1, rowlen
            k = k + 1
            sendbuf(k) = local_grid(i, j)
        end do
    end do

    !receive for only 0
    if (rank == 0) then
        allocate(recvbuf(rowlen * collen))
    endif

    !gather using Gatherv for uneven distribution
    call MPI_Gatherv(sendbuf, rowlen * local_collens, MPI_INTEGER, &
                     recvbuf, sendcounts, displs, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    !reshape and print
    if (rank == 0) then
        ! Clean up old full_grid if it exists
        if (allocated(full_grid)) deallocate(full_grid)
        allocate(full_grid(1:rowlen, 1:collen))
        
        full_grid = reshape(recvbuf, [rowlen, collen])

        print *, "Final full grid:"
        do i = 1, rowlen
            write(*,'(100I1)', advance='no') full_grid(i, 1:collen)
            print *
        end do
    endif
    
    !clean up
    if (allocated(sendbuf)) deallocate(sendbuf)
    if (allocated(recvbuf)) deallocate(recvbuf)
    if (allocated(sendcounts)) deallocate(sendcounts)
    if (allocated(displs)) deallocate(displs)
    if (allocated(big_buff)) deallocate(big_buff)
    if (allocated(full_grid)) deallocate(full_grid)
    if (allocated(local_grid)) deallocate(local_grid)
    if (allocated(next)) deallocate(next)
    
    call MPI_Finalize(ierr)
end program GOL_MPI