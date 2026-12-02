program adaptive_regression
    use moi_heat, only: rk, nq, np, pi, qtree, tree_uniform, tree_nleaves, box_nodes
    use moi_tree, only: box_geom, tree_leaf_at, tree_find
    use moi_outer_probe, only: adaptive_heat => outer_probe_heat, adapt_options, adapt_info
    use iso_fortran_env, only: int64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none

    type(qtree) :: tin, carry
    real(rk), allocatable :: v(:,:), ucar(:,:)
    integer(int64) :: hz
    external moi_reset_entries, moi_get_entries, moi_get_trace
    real(rk), parameter :: d = 0.5_rk, eps = 1.0e-12_rk
    real(rk), parameter :: hs(2) = [0.0005_rk, 0.03_rk]
    real(rk), parameter :: tols(3) = [2.0e-5_rk, 1.0e-6_rk, 5.0e-6_rk]
    integer :: pu, su, au, tu, mu, wu, mode, ih, it, b, i, j, failures, cmd_stat, os_len
    real(rk) :: x(nq), z(nq)
    character(30) :: cid
    character(32) :: os_env
    type(adapt_options) :: opt

    call get_environment_variable('OS', os_env, length=os_len)
    if (os_len > 0 .and. trim(os_env) == 'Windows_NT') then
        call execute_command_line('if not exist results mkdir results', exitstat=cmd_stat)
    else
        call execute_command_line('mkdir -p results', exitstat=cmd_stat)
    end if
    open(newunit=au, file='results/accuracy.csv', status='replace')
    open(newunit=mu, file='results/mesh.csv', status='replace')
    open(newunit=tu, file='results/timing.csv', status='replace')
    open(newunit=wu, file='results/work.csv', status='replace')
    open(newunit=pu, file='results/adaptive1.csv', status='replace')
    write(pu, '(a)') 'case_id,status,output_leaves,rounds,entries,probe_max,dense_exact,' // &
        'atol,min_level,max_level,max_iter,max_work_leaves'
    open(newunit=su, file='results/stages.csv', status='replace')
    write(su, '(a)') 'case_id,version,source,up,m2l,down,evaluate,near,recv'
    write(au, '(a)') 'case_id,mode,step,ds,total_ds,atol,input_leaves,output_leaves,' // &
        'min_level,max_level,status,full_entries,clip_entries,probe_max,topology_diff,' // &
        'clip_full,node_exact,dense_exact,seam,bottom,top,rounds'
    write(mu, '(a)') 'case_id,level,icol,irow,x0,z0,width,center_u'
    write(tu, '(a)') 'case_id,round,slot,version,entries,kernel_ms,total_ms,last_cutoff,' // &
        'last_npw,last_maxlevel,last_near,status,output_leaves,rounds,probe_max'
    write(wu, '(a)') 'case_id,version,iteration,work_leaves'
    open(newunit=opt%trace_unit, file='results/round_trace.csv', status='replace')

    call system_clock(count_rate=hz)
    call moi_reset_entries()
    failures = 0
    call tree_uniform(tin, 3)
    allocate(v(np, tin%nbox))
    opt%min_level = 1; opt%max_level = 5; opt%max_iter = 6
    opt%max_work_leaves = 2048; opt%rtol = 0.0_rk

    do mode = 1, 3
        v = 0.0_rk
        do b = 1, tin%nbox
            if (tin%child(1, b) /= 0) cycle
            call box_nodes(tin, b, x, z)
            do j = 1, nq
                do i = 1, nq
                    v(i + nq*(j - 1), b) = exact(x(i), z(j), 0.0_rk)
                end do
            end do
        end do
        do ih = 1, 2
            do it = 1, size(tols)
                if (mode == 3 .and. it /= 2) cycle
                opt%atol = tols(it)
                write(cid, '("m",i1,"_h",i1,"_t",i1)') mode, ih, it
                call check(tin, v, hs(ih), hs(ih), trim(cid), 1, carry, ucar)
                if (mode == 2 .and. ih == 1 .and. it == 2) then
                    block
                        type(qtree) :: second
                        real(rk), allocatable :: u2(:,:)
                        call check(carry, ucar, hs(2), hs(1) + hs(2), &
                            trim(cid)//'_next', 2, second, u2)
                    end block
                end if
                call benchmark(trim(cid), hs(ih))
            end do
        end do
    end do

    close(au); close(wu); close(mu); close(tu); close(pu); close(su); close(opt%trace_unit)
    if (failures /= 0) then
        print *, 'Failed cases:', failures
        error stop 'regression failure: see results/accuracy.csv'
    end if
    print *, 'PASS: actual counts, full/clip topology, node values, boundary traces'

contains

    real(rk) function exact(xx, zz, h)
        real(rk), intent(in) :: xx, zz, h
        integer :: k
        real(rk), parameter :: ak(0:4) = [35, 56, 28, 8, 1] / 128.0_rk
        if (mode == 3) then
            exact = cos(2*pi*xx)*sin(2*pi*zz)*exp(-8*pi*pi*h) + &
                0.2_rk*sin(4*pi*xx)*sin(4*pi*zz)*exp(-32*pi*pi*h)
            return
        end if
        exact = cos(2*pi*xx)*sin(pi*zz)*exp(-5*pi*pi*h)
        if (mode == 2) then
            do k = 0, 4
                exact = exact + 0.7_rk*ak(k)*cos(2*pi*k*(xx - 0.23_rk)) * &
                    sin(3*pi*zz)*exp(-(4*k*k + 9)*pi*pi*h)
            end do
        end if
    end function exact

    real(rk) function periodic_ref(xx, zz, h, prior)
        real(rk), intent(in) :: xx, zz, h, prior
        integer :: k, j, l
        real(rk) :: p(2)
        real(rk), parameter :: ak(0:4) = [35, 56, 28, 8, 1] / 128.0_rk
        if (mode == 3) then
            periodic_ref = exact(xx, zz, h + prior)
            return
        end if
        do j = 1, 2
            l = 2*j - 1
            p(j) = 2.0_rk / (pi*l)
            do k = 1, 128
                p(j) = p(j) + 4.0_rk*l / (pi*(l*l - 4*k*k)) * &
                    exp(-4*pi*pi*k*k*h)*cos(2*pi*k*zz)
            end do
        end do
        periodic_ref = cos(2*pi*xx)*exp(-4*pi*pi*h - 5*pi*pi*prior)*p(1)
        if (mode == 2) then
            do k = 0, 4
                periodic_ref = periodic_ref + 0.7_rk*ak(k)*cos(2*pi*k*(xx - 0.23_rk)) * &
                    p(2)*exp(-4*pi*pi*k*k*h - (4*k*k + 9)*pi*pi*prior)
            end do
        end if
    end function periodic_ref

    real(rk) function at(t, u, xx, zz)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: u(:,:), xx, zz
        integer :: leaf, m, n, k
        real(rk) :: xn(nq), zn(nq), wx(nq), wz(nq)
        leaf = tree_leaf_at(t, xx, zz)
        call box_nodes(t, leaf, xn, zn)
        wx = 1.0_rk; wz = 1.0_rk
        do m = 1, nq
            do k = 1, nq
                if (k == m) cycle
                wx(m) = wx(m)*(xx - xn(k)) / (xn(m) - xn(k))
                wz(m) = wz(m)*(zz - zn(k)) / (zn(m) - zn(k))
            end do
        end do
        at = 0.0_rk
        do n = 1, nq
            do m = 1, nq
                at = at + wx(m)*wz(n)*u(m + nq*(n - 1), leaf)
            end do
        end do
    end function at

    subroutine check(t, src, h, hh, id, step, tc, uc)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: src(:,:), h, hh
        character(*), intent(in) :: id
        integer, intent(in) :: step
        type(qtree), intent(out) :: tc
        real(rk), allocatable, intent(out) :: uc(:,:)
        type(qtree) :: tp, tf
        type(adapt_info) :: sp, sf, sc
        integer, allocatable :: wp(:), wf(:), wc(:)
        real(rk), allocatable :: up(:,:), uf(:,:)
        integer(int64) :: before, after, nf, nc, np_cnt
        integer :: l, k, levlo, levhi, n, topodiff, ii, jj
        real(rk) :: cx, cz, w, xn(nq), zn(nq), ab, nd, grid, bot, top, seam, xx, zz

        call moi_get_entries(before)
        call adaptive_heat(t, src, d, h/d, eps, .false., opt, tf, uf, sf, wf)
        call moi_get_entries(after)
        nf = after - before
        before = after
        call adaptive_heat(t, src, d, h/d, eps, .true., opt, tc, uc, sc, wc)
        call moi_get_entries(after)
        nc = after - before
        if (nf /= sf%iterations .or. nc /= sc%iterations .or. nf /= nc .or. nf < 1) &
            error stop 'actual entry counts disagree'
        if (size(wc) /= nc .or. size(wf) /= nf .or. any(wc /= wf)) &
            error stop 'work histories disagree'
        do n = 1, size(wc)
            write(wu, '(*(g0,:,","))') id, 'full', n, wf(n)
            write(wu, '(*(g0,:,","))') id, 'clip', n, wc(n)
        end do

        topodiff = 0; ab = 0.0_rk; nd = 0.0_rk; levlo = 99; levhi = 0
        do l = 1, tc%nbox
            if (tc%child(1, l) /= 0) cycle
            levlo = min(levlo, tc%level(l))
            levhi = max(levhi, tc%level(l))
            call box_geom(tc, l, cx, cz, w)
            write(mu, '(*(g0,:,","))') id, tc%level(l), tc%icol(l), tc%irow(l), &
                cx - w/2, cz - w/2, w, at(tc, uc, cx, cz)
            k = tree_find(tf, tc%level(l), tc%icol(l), tc%irow(l))
            if (k /= 0) then
                if (tf%child(1, k) /= 0) k = 0
            end if
            if (k == 0) then
                topodiff = topodiff + 1
            else
                ab = max(ab, maxval(abs(uc(:, l) - uf(:, k))))
            end if
            if (.not. all(ieee_is_finite(uc(:, l)))) error stop 'nonfinite clip'
            call box_nodes(tc, l, xn, zn)
            do jj = 1, nq
                do ii = 1, nq
                    nd = max(nd, abs(uc(ii + nq*(jj - 1), l) - exact(xn(ii), zn(jj), hh)))
                end do
            end do
        end do

        do k = 1, tf%nbox
            if (tf%child(1, k) /= 0) cycle
            if (.not. all(ieee_is_finite(uf(:, k)))) error stop 'nonfinite full'
            l = tree_find(tc, tf%level(k), tf%icol(k), tf%irow(k))
            if (l /= 0) then
                if (tc%child(1, l) /= 0) l = 0
            end if
            if (l == 0) topodiff = topodiff + 1
        end do

        grid = 0.0_rk; top = 0.0_rk; bot = 0.0_rk; seam = 0.0_rk
        do jj = 1, 65
            zz = (jj - 0.5_rk) / 65
            do ii = 1, 65
                xx = (ii - 0.5_rk) / 65
                grid = max(grid, abs(at(tc, uc, xx, zz) - exact(xx, zz, hh)))
            end do
        end do
        do n = 1, 256
            xx = (n - 0.5_rk) / 256
            seam = max(seam, abs(at(tc, uc, 0.0_rk, xx) - &
                at(tc, uc, 1.0_rk - spacing(1.0_rk), xx)))
            bot = max(bot, abs(at(tc, uc, xx, 0.0_rk)))
            top = max(top, abs(at(tc, uc, xx, 1.0_rk)))
        end do

        write(au, '(*(g0,:,","))') id, mode, step, h, hh, opt%atol, tree_nleaves(t), &
            tree_nleaves(tc), levlo, levhi, sc%status, nf, nc, sc%max_error, topodiff, &
            ab, nd, grid, seam, bot, top, sc%rounds
        write(su, '(*(g0,:,","))') id, 'full', sf%work_counts, sf%receivers
        write(su, '(*(g0,:,","))') id, 'clip', sc%work_counts, sc%receivers
        if (any(sc%work_counts(1:2) /= sf%work_counts(1:2)) .or. &
            any(sc%work_counts(3:6) > sf%work_counts(3:6))) error stop 'stage counts'
        if (sf%rounds /= sc%rounds .or. sc%rounds < nc) error stop 'round count'

        call moi_get_entries(before)
        call adaptive_heat(t, src, d, h/d, eps, .false., opt, tp, up, sp, wp, &
            periodic1=.true.)
        call moi_get_entries(after)
        np_cnt = after - before
        if (np_cnt /= sp%iterations) error stop 'adaptive1 count'
        do n = 1, size(wp)
            write(wu, '(*(g0,:,","))') id, 'adaptive1', n, wp(n)
        end do
        write(su, '(*(g0,:,","))') id, 'adaptive1', sp%work_counts, sp%receivers

        block
            real(rk) :: perr
            integer :: nl
            perr = -1.0_rk; nl = 0
            if (tp%nbox > 0) then
                nl = tree_nleaves(tp); perr = 0.0_rk
                do jj = 1, 65
                    zz = (jj - 0.5_rk) / 65
                    do ii = 1, 65
                        xx = (ii - 0.5_rk) / 65
                        perr = max(perr, abs(at(tp, up, xx, zz) - periodic_ref(xx, zz, h, hh - h)))
                    end do
                end do
            end if
            write(pu, '(*(g0,:,","))') id, sp%status, nl, sp%rounds, np_cnt, &
                sp%max_error, perr, opt%atol, opt%min_level, opt%max_level, &
                opt%max_iter, opt%max_work_leaves
            if (sp%converged .and. (perr < 0.0_rk .or. perr > 6*opt%atol + 2.0e-7_rk &
                .or. sp%max_error > opt%atol)) error stop 'periodic reference failed'
        end block

        flush(au); flush(mu); flush(wu)
        if (.not. (sc%converged .and. sf%converged) .or. topodiff /= 0 .or. ab > 1.0e-12_rk &
            .or. max(nd, grid) > 6*opt%atol + 2.0e-7_rk &
            .or. max(seam, bot, top) > 12*opt%atol + 2.0e-7_rk) failures = failures + 1
    end subroutine check

    subroutine benchmark(id, h)
        character(*), intent(in) :: id
        real(rk), intent(in) :: h
        type(qtree) :: tr
        type(adapt_info) :: st
        real(rk), allocatable :: u(:,:)
        integer :: rr, q, version, meta(6), ord(3, 6)
        integer(int64) :: before, after, a, b, n, work(6)
        real(rk) :: kern
        character(len=9), parameter :: names(3) = [character(9) :: 'full', 'clip', 'adaptive1']

        ord = reshape([1, 2, 3, 2, 3, 1, 3, 1, 2, 3, 2, 1, 2, 1, 3, 1, 3, 2], [3, 6])
        do rr = 0, 6
            do q = 1, 3
                version = ord(q, max(rr, 1))
                call moi_get_entries(before)
                write(opt%trace_unit, '(*(g0,:,","))') 'RUN', id, rr, q, trim(names(version))
                call system_clock(a)
                call adaptive_heat(tin, v, d, h/d, eps, version == 2, opt, tr, u, st, &
                    periodic1=(version == 3))
                kern = st%kernel_seconds
                call system_clock(b)
                call moi_get_entries(after)
                n = after - before
                if (n /= st%iterations) error stop 'adaptive timed entry count'
                if (rr > 0) then
                    call moi_get_trace(meta, work)
                    write(tu, '(*(g0,:,","))') id, rr, q, trim(names(version)), n, &
                        1000*kern, 1000.0_rk*(b - a)/hz, meta(2), meta(3), meta(4), &
                        work(6), st%status, count(tr%child(1, 1:tr%nbox) == 0), &
                        st%rounds, st%max_error
                end if
            end do
        end do
        flush(tu)
    end subroutine benchmark

end program adaptive_regression
