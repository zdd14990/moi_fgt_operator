program native_chain
    use moi_native, only: native_heat, native_stats, NATIVE_FULL, NATIVE_CLIP, &
        NATIVE_OK, NATIVE_BAD_ARG, NATIVE_CAPACITY
    use moi_heat, only: rk, np, pi, qtree, tree_uniform, tree_nleaves
    use moi_tree, only: tree_new, tree_split, tree_balance, tree_sample, tree_max_level
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use iso_fortran_env, only: int64
    implicit none

    type(qtree) :: t, a, b, bad_tree, sparse
    type(native_stats) :: q
    real(rk), allocatable :: v(:,:), u(:,:), w(:,:), u_ref(:,:), v_nan(:,:)
    real(rk) :: eps, nan_val
    integer :: k, l, i, j, mode, status, seed
    character(60) :: arg

    call get_command_argument(1, arg); read(arg, *) mode
    call get_command_argument(2, arg); read(arg, *) eps
    call get_command_argument(3, arg); read(arg, *) seed

    ! 1. Contract & input-guard self-tests
    call tree_uniform(b, 2)
    allocate(w(np, b%nbox))
    w = 0.0_rk
    call tree_sample(b, initial, w)

    ! Default extra_levels=1 cannot jump 2 levels (L2 -> L4 at eps=1e-12), returning NATIVE_CAPACITY;
    ! extra_levels=2 succeeds at eps=1e-12 (2 waves), and extra_levels=3 succeeds at eps=1e-14 (3 waves, L2 -> L5).
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, mode, a, u, status)
    if (status /= NATIVE_CAPACITY) error stop 'expected 2-wave depth capacity status'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, NATIVE_FULL, a, u_ref, status, &
        extra_levels=2)
    if (status /= NATIVE_OK) error stop 'extra_levels=2 full failed'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, NATIVE_CLIP, a, u, status, &
        extra_levels=2)
    if (status /= NATIVE_OK) error stop 'extra_levels=2 clip failed'
    if (maxval(abs(u - u_ref)) > 1.0e-14_rk) error stop 'extra_levels=2 clip mismatch'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-14_rk, mode, a, u, status, extra_levels=2)
    if (status /= NATIVE_CAPACITY) error stop 'expected 3-wave depth capacity status'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-14_rk, NATIVE_FULL, a, u_ref, status, &
        extra_levels=3)
    if (status /= NATIVE_OK) error stop 'extra_levels=3 full failed'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-14_rk, NATIVE_CLIP, a, u, status, &
        extra_levels=3)
    if (status /= NATIVE_OK) error stop 'extra_levels=3 clip failed'
    if (maxval(abs(u - u_ref)) > 1.0e-14_rk) error stop 'extra_levels=3 clip mismatch'

    ! Optional clamp_level=.true. caps multi-wave refinement at input_max + extra_levels
    ! instead of failing with NATIVE_CAPACITY, matching bitwise between FULL and CLIP.
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-14_rk, NATIVE_FULL, a, u_ref, status, &
        extra_levels=1, clamp_level=.true.)
    if (status /= NATIVE_OK .or. tree_max_level(a) /= 3) error stop 'clamp_level full failed'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-14_rk, NATIVE_CLIP, a, u, status, &
        extra_levels=1, clamp_level=.true.)
    if (status /= NATIVE_OK .or. maxval(abs(u - u_ref)) > 0.0_rk) &
        error stop 'clamp_level clip mismatch'

    ! Invalid parameter & route=2 (NATIVE_CAPACITY collision) rejection
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-8_rk, NATIVE_CAPACITY, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'route=2 must be rejected'
    call native_heat(b, w, -0.5_rk, 1.0e-4_rk, 1.0e-8_rk, mode, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'negative diffusivity not rejected'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0_rk, mode, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'eps>=1 not rejected'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-20_rk, mode, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'sub-double eps not rejected'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-200_rk, mode, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'extreme tiny eps not rejected'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-8_rk, mode, a, u, status, extra_levels=-1)
    if (status /= NATIVE_BAD_ARG) error stop 'negative extra_levels not rejected'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-8_rk, mode, a, u, status, max_boxes=0)
    if (status /= NATIVE_BAD_ARG) error stop 'nonpositive max_boxes not rejected'

    nan_val = ieee_value(0.0_rk, ieee_quiet_nan)
    v_nan = w
    v_nan(1, b%nbox) = nan_val
    call native_heat(b, v_nan, 0.5_rk, 1.0e-4_rk, 1.0e-8_rk, mode, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'NaN leaf input not rejected'

    ! Non-2:1-balanced input tree must be rejected with NATIVE_BAD_ARG
    call tree_new(bad_tree, 64)
    call tree_split(bad_tree, 1)
    call tree_split(bad_tree, 2)
    call tree_split(bad_tree, 6)
    deallocate(v_nan)
    allocate(v_nan(np, bad_tree%nbox))
    v_nan = 0.0_rk
    call native_heat(bad_tree, v_nan, 0.5_rk, 1.0e-4_rk, 1.0e-8_rk, mode, a, u, status)
    if (status /= NATIVE_BAD_ARG) error stop 'unbalanced input tree not rejected'

    ! Zero source and source->zero->source replay test
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-10_rk, NATIVE_CLIP, a, u_ref, status)
    if (status /= NATIVE_OK) error stop 'pre-zero reference solve failed'
    deallocate(v_nan)
    allocate(v_nan(np, b%nbox))
    v_nan = 0.0_rk
    call native_heat(b, v_nan, 0.5_rk, 1.0e-4_rk, 1.0e-10_rk, NATIVE_CLIP, &
        a, u, status)
    if (status /= NATIVE_OK .or. maxval(abs(u)) > 0.0_rk) error stop 'zero source nonzero'
    call native_heat(b, w, 0.5_rk, 1.0e-4_rk, 1.0e-10_rk, NATIVE_CLIP, a, u, status)
    if (status /= NATIVE_OK .or. maxval(abs(u - u_ref)) > 0.0_rk) &
        error stop 'source->zero->source state drift'

    ! Sparse L9 balanced tree with bounded max_boxes (verifies non-exponential workspace)
    call tree_new(sparse, 4000)
    k = 1
    do while (k <= sparse%nbox)
        if (sparse%level(k) < 2 .or. (sparse%level(k) < 9 .and. &
            sparse%icol(k) == 1 .and. sparse%irow(k) == 1)) then
            call tree_split(sparse, k)
        end if
        k = k + 1
    end do
    call tree_balance(sparse)
    deallocate(v_nan)
    allocate(v_nan(np, sparse%nbox))
    v_nan = 0.0_rk
    call tree_sample(sparse, initial, v_nan)
    call native_heat(sparse, v_nan, 0.5_rk, 1.0e-5_rk, 1.0e-6_rk, NATIVE_CLIP, &
        a, u, status, max_boxes=40000)
    if (status /= NATIVE_OK .or. tree_nleaves(a) < 16) error stop 'sparse L9 max_boxes failed'

    ! 2. Two-step cross-seam adaptive chain
    print '(a)', 'BEGIN_CHAIN'
    call tree_new(t, 2000)
    k = 1
    do while (k <= t%nbox)
        l = t%level(k); i = t%icol(k); j = t%irow(k)
        if (l < 4 .or. (l == 4 .and. min(i, 17 - i) <= 2 .and. abs(2*j - 17) < 8)) then
            call tree_split(t, k)
        end if
        k = k + 1
    end do
    allocate(v(np, t%nbox))
    v = 0.0_rk
    call tree_sample(t, initial, v)

    call native_heat(t, v, 0.5_rk, 1.0e-4_rk, eps, mode, b, w, status, max_boxes=10)
    if (status /= NATIVE_CAPACITY) error stop 'capacity status'

    call native_heat(t, v, 0.5_rk, 1.0e-4_rk, eps, seed, a, u, status, q)
    call dump(1, a, u, status, q)
    ! Second step consumes the exact returned tree and field without resampling.
    call native_heat(a, u, 0.5_rk, 1.0e-4_rk, eps, mode, b, w, status, q)
    call dump(2, b, w, status, q)

contains

    real(rk) function initial(x, z)
        real(rk), intent(in) :: x, z
        initial = (cos(2*pi*x) + 0.3_rk*sin(4*pi*x)) * sin(pi*z)
    end function initial

    subroutine dump(step, tr, fld, st, stats)
        integer, intent(in) :: step, st
        type(qtree), intent(in) :: tr
        real(rk), allocatable, intent(in) :: fld(:,:)
        type(native_stats), intent(in) :: stats
        integer :: idx, m
        if (st /= 0) then
            print *, 'step/status', step, st
            stop 2
        end if
        write(*, '(*(g0,:,","))') 'STEP', step, stats%sources, stats%calls, &
            stats%audit, stats%work, stats%kernel_ms, stats%total_ms
        do idx = 1, tr%nbox
            if (tr%child(1, idx) /= 0) cycle
            write(*, '(A,4(1X,I0),64(1X,Z16.16))') 'NODE', step, &
                tr%level(idx), tr%icol(idx), tr%irow(idx), &
                (transfer(fld(m, idx), 0_int64), m = 1, np)
        end do
    end subroutine dump

end program native_chain
