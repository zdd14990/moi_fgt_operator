program adaptive_probe
    use moi_heat, only: rk, np, pi, qtree, tree_uniform, tree_nleaves
    use moi_adaptive, only: adaptive_heat, adaptive_stats
    use moi_tree, only: tree_new, tree_split, tree_balance, tree_sample
    use iso_fortran_env, only: int64
    implicit none

    type(qtree) :: src, returned
    type(adaptive_stats) :: q
    real(rk), allocatable :: v(:,:), u(:,:)
    integer :: mode, lev, rep, nrep, trace, b, i, j, io, status, n_extra
    real(rk) :: eps, h
    character(40) :: arg, kind

    call get_command_argument(1, arg); read(arg, *) mode
    call get_command_argument(2, arg); read(arg, *) eps
    call get_command_argument(3, arg); read(arg, *) lev
    call get_command_argument(4, arg); read(arg, *) nrep
    call get_command_argument(5, arg); read(arg, *) trace
    call get_command_argument(6, kind)

    h = 5.0e-6_rk
    if (kind == 'wall') h = 5.0e-4_rk
    if (kind == 'wide') h = 0.03_rk
    if (kind == 'coarsen2d') h = 2.0e-5_rk
    if (command_argument_count() >= 7) then
        call get_command_argument(7, arg)
        read(arg, *) h
    end if
    n_extra = 1
    if (command_argument_count() >= 8) then
        call get_command_argument(8, arg)
        read(arg, *) n_extra
    end if

    if (kind == 'coarsen2d') then
        call tree_new(src, 8000)
        b = 1
        do while (b <= src%nbox)
            if (src%level(b) < 3) then
                call tree_split(src, b)
            else if (src%level(b) < 5) then
                if (src%icol(b) <= 2**(src%level(b) - 1) .and. &
                    src%irow(b) <= 2**(src%level(b) - 1)) then
                    call tree_split(src, b)
                end if
            end if
            b = b + 1
        end do
        call tree_balance(src)
    else
        call tree_uniform(src, lev)
    end if

    allocate(v(np, src%nbox))
    v = 0.0_rk
    call tree_sample(src, initial, v)

    do rep = 0, nrep
        call adaptive_heat(src, v, 1.0_rk, h, eps, mode, returned, u, status, q, &
            extra_levels=n_extra, clamp_level=(kind == 'coarsen2d'))
        if (status /= 0) then
            print *, 'adaptive status', status
            stop 1
        end if
        write(*, '(*(g0,:,","))') 'ADAPTIVE', rep, q%nb, q%actual, q%cap, &
            tree_nleaves(returned), q%calls, q%kernel_ms, q%total_ms
        if (trace /= 0) write(*, '(*(g0,:,","))') 'AUDIT', q%audit, q%meta, q%work
        if (rep /= nrep) cycle
        if (kind == '') then
            open(newunit=io, file='field.bin', form='unformatted', &
                access='stream', status='new')
        end if
        do i = 1, returned%nbox
            if (returned%child(1, i) /= 0) cycle
            if (kind /= '') then
                write(*, '(A,3(1X,I0),64(1X,Z16.16))') 'LEAF', &
                    returned%level(i), returned%icol(i), returned%irow(i), &
                    (transfer(u(j, i), 0_int64), j = 1, np)
            else
                write(io) returned%level(i), returned%icol(i), returned%irow(i), u(:, i)
            end if
        end do
        if (kind == '') close(io)
    end do

contains

    real(rk) function initial(x, z)
        real(rk), intent(in) :: x, z
        real(rk) :: r2
        initial = cos(pi*(x - 0.375_rk))**8 * (sin(2*pi*z) + 0.25_rk*sin(4*pi*z))
        if (kind == 'wall') initial = z * (1.0_rk - z)
        if (kind == 'wide') initial = (cos(2*pi*x) + 0.3_rk*sin(4*pi*x)) * sin(pi*z)
        if (kind == 'coarsen2d') then
            r2 = ((x - 0.75_rk)**2 + (z - 0.72_rk)**2) / 0.035_rk**2
            initial = 0.05_rk * sin(pi*z) * cos(2*pi*x)
            if (r2 < 1.0_rk) initial = initial + exp(-r2 / (1.0_rk - r2)) * sin(pi*z)
        end if
    end function initial

end program adaptive_probe
