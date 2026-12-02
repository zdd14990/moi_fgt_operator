! Legacy outer-loop adaptive physical OUTPUT mesh reference (fixed-tree FGT probe).
module moi_outer_probe
    use moi_heat, only: rk, np, nq, qtree, heat_plan, heat_times, &
        prepare_heat, heat_full, heat_clipped, heat_periodic
    use moi_cheb, only: interp_matrix
    use moi_map, only: build_optree, MODE_DP, MODE_MOI
    use moi_tree, only: tree_new, tree_split, tree_find, tree_leaf_at, &
        box_geom, tree_eval_box, tree_nleaves
    use ieee_arithmetic, only: ieee_is_finite
    use iso_fortran_env, only: int64
    implicit none
    private
    public :: outer_probe_heat, adapt_options, adapt_info

    type adapt_options
        integer :: min_level = 1, max_level = 4, max_iter = 5, max_work_leaves = 1024
        real(rk) :: atol = 1.0e-7_rk, rtol = 0.0_rk
        integer :: trace_unit = 0
    end type adapt_options

    type adapt_info
        logical :: converged = .false.
        integer :: iterations = 0, rounds = 0, status = 3
        real(rk) :: kernel_seconds = 0.0_rk, max_error = 0.0_rk
        integer(int64) :: work_counts(6) = 0_int64, receivers = 0_int64
    end type adapt_info

contains

    logical function split_ok(t, b) result(ok)
        type(qtree), intent(inout) :: t
        integer, intent(in) :: b
        ok = t%nbox + 4 <= t%hard_cap
        if (ok) call tree_split(t, b)
    end function split_ok

    logical function balance_ok(t, dp) result(ok)
        type(qtree), intent(inout) :: t
        logical, intent(in) :: dp
        integer :: b, l, n, dx, dz, i, j, cover
        logical :: changed
        ok = .false.
        do
            changed = .false.
            do b = 1, t%nbox
                if (t%child(1, b) /= 0) cycle
                l = t%level(b)
                if (l < 2) cycle
                n = 2**l
                do dz = -1, 1
                    j = t%irow(b) + dz
                    if (dp) j = modulo(j - 1, n) + 1
                    if (j < 1 .or. j > n) cycle
                    do dx = -1, 1
                        if (dx == 0 .and. dz == 0) cycle
                        i = modulo(t%icol(b) + dx - 1, n) + 1
                        if (tree_find(t, l - 1, (i + 1)/2, (j + 1)/2) /= 0) cycle
                        cover = tree_leaf_at(t, (i - 0.5_rk)/n, (j - 0.5_rk)/n)
                        if (.not. split_ok(t, cover)) return
                        changed = .true.
                    end do
                end do
            end do
            if (.not. changed) exit
        end do
        ok = .true.
    end function balance_ok

    logical function make_work(src, cand, cap, work, dp) result(ok)
        type(qtree), intent(in) :: src, cand
        logical, intent(in) :: dp
        integer, intent(in) :: cap
        type(qtree), intent(out) :: work
        integer :: b, l, i, j, bs, bc
        logical :: cut
        ok = .false.
        call tree_new(work, min(5, cap))
        work%hard_cap = cap
        b = 1
        do while (b <= work%nbox)
            l = work%level(b); i = work%icol(b); j = work%irow(b)
            bs = tree_find(src, l, i, j)
            bc = tree_find(cand, l, i, j)
            cut = bc /= 0
            if (bs /= 0) cut = cut .or. src%child(1, bs) /= 0
            if (cut) then
                if (.not. split_ok(work, b)) return
            end if
            b = b + 1
        end do
        ok = balance_ok(work, dp)
    end function make_work

    logical function same_mesh(a, b) result(same)
        type(qtree), intent(in) :: a, b
        integer :: n
        same = .false.
        n = a%nbox
        if (n /= b%nbox .or. n == 0) return
        if (.not. (allocated(b%level) .and. allocated(b%icol) .and. allocated(b%irow) &
            .and. allocated(b%parent) .and. allocated(b%child))) return
        same = all(a%level(:n) == b%level(:n)) &
            .and. all(a%icol(:n) == b%icol(:n)) &
            .and. all(a%irow(:n) == b%irow(:n)) &
            .and. all(a%parent(:n) == b%parent(:n)) &
            .and. all(a%child(:, :n) == b%child(:, :n))
    end function same_mesh

    subroutine solve_once(src, v, d, s, eps, clipped, work, fw, tsec, dp)
        type(qtree), intent(in) :: src, work
        real(rk), intent(in) :: v(:,:), d, s, eps
        logical, intent(in) :: clipped, dp
        real(rk), allocatable, intent(out) :: fw(:,:)
        real(rk), intent(out) :: tsec
        real(rk), allocatable :: density(:,:)
        type(heat_plan) :: p
        type(heat_times) :: clock
        integer :: b, source
        real(rk) :: cx, cz, w, f(nq, nq)
        allocate(density(np, work%nbox), fw(np, work%nbox))
        density = 0.0_rk
        do b = 1, work%nbox
            if (work%child(1, b) /= 0) cycle
            call box_geom(work, b, cx, cz, w)
            source = tree_leaf_at(src, cx, cz)
            if (src%level(source) > work%level(b)) error stop 'join coarsened original source'
            if (src%level(source) == work%level(b)) then
                density(:, b) = v(:, source)
            else
                call tree_eval_box(src, v, cx, cz, w, f)
                density(:, b) = reshape(f, [np])
            end if
        end do
        p%nbox = work%nbox
        if (dp) then
            call build_optree(work, MODE_DP, p%dp)
            call heat_periodic(p, d, s, eps, density, fw, clock)
            tsec = clock%backend
            return
        end if
        call build_optree(work, MODE_MOI, p%moi)
        if (clipped) then
            call heat_clipped(p, d, s, eps, density, fw, clock)
        else
            call heat_full(p, d, s, eps, density, fw, clock)
        end if
        tsec = clock%backend
    end subroutine solve_once

    subroutine assess(work, fw, cand, u, bad, errmax, atol, rtol, dp, body, wall)
        type(qtree), intent(in) :: work, cand
        real(rk), intent(in) :: fw(:,:), atol, rtol
        logical, intent(in) :: dp
        real(rk), allocatable, intent(out) :: u(:,:)
        logical, allocatable, intent(out) :: bad(:)
        real(rk), intent(out) :: errmax, body, wall
        real(rk), allocatable :: amp(:), err(:)
        real(rk) :: cx, cz, w, f(nq, nq), mz(1, nq), trace
        integer :: b, p
        allocate(u(np, cand%nbox), bad(cand%nbox), amp(cand%nbox), err(cand%nbox))
        u = 0.0_rk; err = 0.0_rk; amp = 0.0_rk
        do p = 1, cand%nbox
            if (cand%child(1, p) /= 0) cycle
            call box_geom(cand, p, cx, cz, w)
            call tree_eval_box(work, fw, cx, cz, w, f)
            u(:, p) = reshape(f, [np])
        end do
        do b = 1, work%nbox
            if (work%child(1, b) /= 0) cycle
            call box_geom(work, b, cx, cz, w)
            p = tree_leaf_at(cand, cx, cz)
            call tree_eval_box(cand, u, cx, cz, w, f)
            if (.not. all(ieee_is_finite(f)) .or. .not. all(ieee_is_finite(fw(:, b)))) &
                error stop 'nonfinite heat probe'
            err(p) = max(err(p), maxval(abs(reshape(f, [np]) - fw(:, b))))
            amp(p) = max(amp(p), maxval(abs(fw(:, b))))
        end do
        body = maxval(err)
        wall = 0.0_rk
        if (.not. dp) then
            do p = 1, cand%nbox
                if (cand%child(1, p) /= 0) cycle
                f = reshape(u(:, p), [nq, nq])
                trace = 0.0_rk
                if (cand%irow(p) == 1) then
                    call interp_matrix([-1.0_rk], mz)
                    trace = maxval(abs(matmul(f, mz(1, :))))
                end if
                if (cand%irow(p) == 2**cand%level(p)) then
                    call interp_matrix([1.0_rk], mz)
                    trace = max(trace, maxval(abs(matmul(f, mz(1, :)))))
                end if
                wall = max(wall, trace)
                err(p) = max(err(p), trace)
            end do
        end if
        bad = err > atol + rtol*amp
        errmax = maxval(err)
    end subroutine assess

    subroutine outer_probe_heat(tin, vin, d, s, eps, clipped, opt, tout, uout, info, &
        work_leaves, periodic1)
        type(qtree), intent(in) :: tin
        real(rk), intent(in) :: vin(:,:), d, s, eps
        logical, intent(in) :: clipped
        logical, intent(in), optional :: periodic1
        type(adapt_options), intent(in) :: opt
        type(qtree), intent(out) :: tout
        real(rk), allocatable, intent(out) :: uout(:,:)
        type(adapt_info), intent(out) :: info
        integer, allocatable, optional, intent(out) :: work_leaves(:)

        logical :: dp, fresh
        type(qtree) :: cand, work, last_work
        integer :: b, cap, nold, meta(6)
        integer(int64) :: counts(6), recv
        external moi_get_trace, moi_get_receivers
        integer, allocatable :: hist(:)
        logical, allocatable :: bad(:)
        real(rk), allocatable :: fw(:,:)
        real(rk) :: dt, body, wall

        dp = .false.
        if (present(periodic1)) dp = periodic1
        if (dp .and. clipped) error stop 'periodic1 has no MOI target mask'
        if (any(shape(vin) /= [np, tin%nbox]) .or. tin%nbox < 1) &
            error stop 'invalid adaptive input shape'
        if (.not. all(ieee_is_finite([d, s, eps, opt%atol, opt%rtol]))) &
            error stop 'nonfinite adaptive parameters'
        if (min(d, s) <= 0.0_rk .or. eps < 1.0e-15_rk .or. eps >= 1.0_rk &
            .or. min(opt%atol, opt%rtol) < 0.0_rk) &
            error stop 'invalid adaptive parameters'
        if (opt%min_level < 0 .or. opt%max_level < opt%min_level .or. opt%max_level > 19) &
            error stop 'invalid level bounds'
        if (opt%max_iter < 1 .or. opt%max_work_leaves < 1 .or. opt%max_work_leaves > 1000000) &
            error stop 'invalid adaptive budget'

        allocate(hist(min(opt%max_iter, opt%max_work_leaves + 1)), uout(np, 0))
        info = adapt_info()
        cap = (4*opt%max_work_leaves - 1) / 3

        search: block
            if (maxval(tin%level(:tin%nbox)) > 21) then
                info%status = 4
                exit search
            end if
            if (tree_nleaves(tin) > opt%max_work_leaves) exit search
            if (4_int64**(opt%min_level + 1) > opt%max_work_leaves) exit search
            call tree_new(cand, min(5, cap))
            cand%hard_cap = cap
            b = 1
            do while (b <= cand%nbox)
                if (cand%level(b) < opt%min_level) then
                    if (.not. split_ok(cand, b)) exit search
                end if
                b = b + 1
            end do
            do
                if (.not. make_work(tin, cand, cap, work, dp)) then
                    info%status = 3
                    exit
                end if
                if (info%iterations == 0) then
                    fresh = .true.
                else
                    fresh = .not. same_mesh(work, last_work)
                end if
                if (fresh) then
                    call solve_once(tin, vin, d, s, eps, clipped, work, fw, dt, dp)
                    info%iterations = info%iterations + 1
                    hist(info%iterations) = tree_nleaves(work)
                    info%kernel_seconds = info%kernel_seconds + dt
                    call moi_get_trace(meta, counts)
                    call moi_get_receivers(recv)
                    info%work_counts = info%work_counts + counts
                    info%receivers = info%receivers + recv
                    last_work = work
                end if
                info%rounds = info%rounds + 1
                call assess(work, fw, cand, uout, bad, info%max_error, opt%atol, rtol=opt%rtol, &
                    dp=dp, body=body, wall=wall)
                if (opt%trace_unit /= 0) then
                    write(opt%trace_unit, '(*(g0,:,","))') info%rounds, tree_nleaves(cand), &
                        count(bad), tree_nleaves(work), merge(1, 0, fresh), &
                        info%iterations, info%max_error, body, wall, meta, &
                        merge(counts, 0_int64, fresh), merge(dt, 0.0_rk, fresh)
                end if
                tout = cand
                if (.not. any(bad)) then
                    info%status = 0
                    info%converged = .true.
                    exit
                end if
                if (any(bad .and. cand%level(1:cand%nbox) >= opt%max_level)) then
                    info%status = 1
                    exit
                end if
                if (info%rounds == opt%max_iter) then
                    info%status = 2
                    exit
                end if
                nold = cand%nbox
                do b = 1, nold
                    if (bad(b)) then
                        if (.not. split_ok(cand, b)) then
                            info%status = 3
                            exit search
                        end if
                    end if
                end do
                if (.not. balance_ok(cand, dp)) then
                    info%status = 3
                    exit
                end if
            end do
        end block search

        if (present(work_leaves)) work_leaves = hist(1:info%iterations)
    end subroutine outer_probe_heat

end module moi_outer_probe
