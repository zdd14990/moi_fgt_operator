program adversarial_stress
    use moi_cheb, only: rk, nq, np, pi, snode, v2c, cheb_init, interp_matrix, tail2d
    use moi_tree, only: qtree, tree_new, tree_split, tree_balance, tree_uniform, &
        tree_sample, tree_nleaves, tree_max_level, tree_leaf_at, tree_eval_pt, &
        tree_eval_box, tree_transfer, tree_norms, tree_valid, box_geom, box_nodes
    use moi_adaptive, only: adaptive_heat, adaptive_stats, MOI_FULL, MOI_CLIP, &
        UNIT_PERIODIC, ADAPTIVE_OK, ADAPTIVE_CAPACITY
    use moi_native, only: native_heat, native_stats, NATIVE_CLIP, NATIVE_OK
    use iso_fortran_env, only: int64
    implicit none

    call cheb_init()
    call test_dissipation_coarsening()
    call test_capacity_and_corners()
    call test_tree_periodicity_and_seam_box()
    call test_parameter_space_regimes()
    call test_memory_and_native_compat()
    print '(A)', 'ALL STAGE-1 ADVERSARIAL & STRESS TESTS PASSED'

contains

    ! 1. Pure dissipation multi-step chain: fine localized plume -> smooth decay -> coarsening to root
    subroutine test_dissipation_coarsening()
        type(qtree) :: tr_c, tr_f, next_c, next_f
        type(adaptive_stats) :: qc, qf
        real(rk), allocatable :: vc(:,:), vf(:,:), uc(:,:), uf(:,:)
        real(rk), parameter :: d_diff = 1.0_rk, eps = 1.0e-8_rk
        real(rk), parameter :: dts(10) = [ &
            2.0e-4_rk, 3.0e-4_rk, 5.0e-4_rk, 8.0e-4_rk, 1.2e-3_rk, &
            2.0e-3_rk, 3.5e-3_rk, 6.0e-3_rk, 1.0e-2_rk, 1.5e-2_rk]
        real(rk) :: t_acc, err_c, l2_prev, linf_prev, l2_now, linf_now, diff_fc
        integer :: step, stc, stf, nl_init, nl_prev

        call build_plume_tree(tr_c)
        tr_f = tr_c
        nl_init = tree_nleaves(tr_c)
        nl_prev = nl_init
        allocate(vc(np, tr_c%nbox), vf(np, tr_f%nbox))
        vc = 0.0_rk; call tree_sample(tr_c, plume_init, vc)
        vf = vc
        call tree_norms(tr_c, vc, l2_prev, linf_prev)
        print '(A,I0,A,I0)', 'POST_DISSIP_INIT,nleaf=', nl_init, ',maxlev=', tree_max_level(tr_c)

        t_acc = 0.0_rk
        do step = 1, size(dts)
            call adaptive_heat(tr_c, vc, d_diff, dts(step), eps, MOI_CLIP, next_c, uc, stc, qc)
            call adaptive_heat(tr_f, vf, d_diff, dts(step), eps, MOI_FULL, next_f, uf, stf, qf)
            if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK) error stop 'dissip chain failed'
            if (.not. tree_valid(next_c) .or. .not. tree_valid(next_f)) error stop 'invalid dissip tree'
            if (next_c%nbox /= next_f%nbox) error stop 'dissip FULL vs CLIP nbox mismatch'
            if (any(next_c%level(:next_c%nbox) /= next_f%level(:next_f%nbox)) .or. &
                any(next_c%icol(:next_c%nbox) /= next_f%icol(:next_f%nbox)) .or. &
                any(next_c%irow(:next_c%nbox) /= next_f%irow(:next_f%nbox))) &
                error stop 'dissip FULL vs CLIP topology mismatch'
            diff_fc = maxval(abs(uc - uf))
            if (diff_fc > 1.0e-14_rk) error stop 'dissip FULL vs CLIP value drift'

            t_acc = t_acc + dts(step)
            err_c = max_plume_err(next_c, uc, t_acc)
            if (err_c > 5.0_rk * eps) then
                print *, 'step=', step, 'err_c=', err_c
                error stop 'dissip error exceeded tolerance bound'
            end if

            call tree_norms(next_c, uc, l2_now, linf_now)
            if (l2_now > l2_prev * (1.0_rk + 1.0e-12_rk) .or. &
                linf_now > linf_prev * (1.0_rk + 1.0e-12_rk)) &
                error stop 'dissip violated L2 dissipation or maximum principle'
            l2_prev = l2_now
            linf_prev = linf_now

            write(*, '("POST_DISSIP_STEP,",I0,",",ES12.5,",",I0,",",I0,",",F8.1,",",' // &
                     'F8.1,",",ES12.5,",",ES10.3,",",F9.4)') &
                step, t_acc, tree_nleaves(next_c), tree_max_level(next_c), &
                qc%audit(3), qc%audit(4), err_c, diff_fc, qc%total_ms

            nl_prev = tree_nleaves(next_c)
            tr_c = next_c; tr_f = next_f
            call move_alloc(uc, vc); call move_alloc(uf, vf)
        end do
        if (nl_prev >= nl_init / 8) error stop 'dissip failed to substantially coarsen leaves'

        ! Also test full coarsening all the way to 1 physical root leaf (L=0, ext level 1 = 4 quadrants)
        call adaptive_heat(tr_c, vc, d_diff, 0.5_rk, 1.0e-3_rk, MOI_CLIP, next_c, uc, stc, qc)
        call adaptive_heat(tr_f, vf, d_diff, 0.5_rk, 1.0e-3_rk, MOI_FULL, next_f, uf, stf, qf)
        if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK) error stop 'deep dissipation failed'
        if (tree_nleaves(next_c) /= 1 .or. tree_nleaves(next_f) /= 1) then
            print *, 'leaves after t+=0.5:', tree_nleaves(next_c), tree_nleaves(next_f)
            error stop 'expected coarsening down to 1 physical root leaf (never merging into supercell)'
        end if
    end subroutine test_dissipation_coarsening

    ! 2. Capacity contracts, root-box UNIT_PERIODIC, extra_levels=0, and multi-wave mrefinelev>=4
    subroutine test_capacity_and_corners()
        type(qtree) :: tr_root, tr_dp1, tr_u2, tr_adapt12, tr_ref6, out_c, out_f, out_ref
        real(rk), allocatable :: v(:,:), v_ref(:,:), uc(:,:), uf(:,:), u_ref(:,:)
        integer :: stc, stf, st_ref, id, i, j
        real(rk) :: xn(nq), zn(nq), err_inf

        ! 2a) UNIT_PERIODIC on root single-leaf tree (nlp=0) with extra_levels=0
        call tree_new(tr_root, 8)
        allocate(v(np, tr_root%nbox))
        v = 1.75_rk
        call adaptive_heat(tr_root, v, 0.5_rk, 1.0e-2_rk, 1.0e-10_rk, UNIT_PERIODIC, &
            out_c, uc, stc, extra_levels=0)
        if (stc /= ADAPTIVE_OK .or. tree_nleaves(out_c) /= 1) error stop 'DP root extra_levels=0 const failed'
        if (maxval(abs(uc(:, 1) - 1.75_rk)) > 1.0e-12_rk) error stop 'DP root const accuracy failed'

        call box_nodes(tr_root, 1, xn, zn)
        do j = 1, nq
            do i = 1, nq
                v(i + nq*(j-1), 1) = 1.0_rk + 0.25_rk*cos(2.0_rk*pi*xn(i))*cos(2.0_rk*pi*zn(j))
            end do
        end do
        ! At eps=1e-10 without clamp, L0 cannot resolve cos(2*pi*x), so it returns ADAPTIVE_CAPACITY;
        ! with clamp_level=.true. (or coarser eps=5e-2), it succeeds on root leaf.
        call adaptive_heat(tr_root, v, 0.5_rk, 1.0e-2_rk, 1.0e-10_rk, UNIT_PERIODIC, &
            out_c, uc, stc, extra_levels=0, clamp_level=.false.)
        if (stc /= ADAPTIVE_CAPACITY) error stop 'DP root unresolved must return ADAPTIVE_CAPACITY'
        call adaptive_heat(tr_root, v, 0.5_rk, 1.0e-2_rk, 5.0e-2_rk, UNIT_PERIODIC, &
            out_c, uc, stc, extra_levels=0, clamp_level=.false.)
        if (stc /= ADAPTIVE_OK .or. tree_nleaves(out_c) /= 1) error stop 'DP root eps=5e-2 failed'
        err_inf = 0.0_rk
        do j = 1, nq
            do i = 1, nq
                err_inf = max(err_inf, abs(uc(i + nq*(j-1), 1) - &
                    (1.0_rk + 0.25_rk*exp(-8.0_rk*pi*pi*5.0e-3_rk)*cos(2.0_rk*pi*xn(i))*cos(2.0_rk*pi*zn(j)))))
            end do
        end do
        print '(A,I0,A,ES12.5)', 'POST_CORNER_DP_ROOT,st=', stc, ',err=', err_inf

        ! 2b) UNIT_PERIODIC coarsening L1 (4 leaves) -> L0 (1 root leaf)
        call tree_uniform(tr_dp1, 1)
        deallocate(v); allocate(v(np, tr_dp1%nbox)); v = 2.5_rk
        call adaptive_heat(tr_dp1, v, 0.5_rk, 1.0e-2_rk, 1.0e-10_rk, UNIT_PERIODIC, &
            out_c, uc, stc)
        if (stc /= ADAPTIVE_OK .or. tree_nleaves(out_c) /= 1 .or. maxval(abs(uc(:,1) - 2.5_rk)) > 1.0e-12_rk) &
            error stop 'DP coarsen L1->L0 failed'

        ! 2c) extra_levels=0, clamp_level=.false. on unresolved L2 tree MUST return ADAPTIVE_CAPACITY
        call tree_uniform(tr_u2, 2)
        deallocate(v); allocate(v(np, tr_u2%nbox)); v = 0.0_rk
        call tree_sample(tr_u2, sharp_wave, v)
        call adaptive_heat(tr_u2, v, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_CLIP, &
            out_c, uc, stc, extra_levels=0, clamp_level=.false.)
        call adaptive_heat(tr_u2, v, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_FULL, &
            out_f, uf, stf, extra_levels=0, clamp_level=.false.)
        if (stc /= ADAPTIVE_CAPACITY .or. stf /= ADAPTIVE_CAPACITY) &
            error stop 'extra_levels=0 clamp=.false. must return ADAPTIVE_CAPACITY'
        print '(A,I0)', 'POST_CORNER_EXTRA0_NOCLAMP,st=', stc

        ! While extra_levels=0, clamp_level=.true. succeeds and matches FULL == CLIP bitwise
        call adaptive_heat(tr_u2, v, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_CLIP, &
            out_c, uc, stc, extra_levels=0, clamp_level=.true.)
        call adaptive_heat(tr_u2, v, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_FULL, &
            out_f, uf, stf, extra_levels=0, clamp_level=.true.)
        if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK .or. maxval(abs(uc - uf)) > 0.0_rk) &
            error stop 'extra_levels=0 clamp=.true. failed'

        ! 2d) Multi-wave >3 refinement (L1/L2 -> L6, 4 waves in 1 FGT call):
        call tree_new(tr_adapt12, 64)
        call tree_split(tr_adapt12, 1)
        call tree_split(tr_adapt12, 2)
        deallocate(v); allocate(v(np, tr_adapt12%nbox)); v = 0.0_rk
        v(:, 6) = 1.0_rk
        call adaptive_heat(tr_adapt12, v, 1.0_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_CLIP, &
            out_c, uc, stc, extra_levels=4, clamp_level=.true.)
        call adaptive_heat(tr_adapt12, v, 1.0_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_FULL, &
            out_f, uf, stf, extra_levels=4, clamp_level=.true.)
        if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK .or. maxval(abs(uc - uf)) > 0.0_rk) &
            error stop 'mrefine4 FULL vs CLIP mismatch'

        ! Prolong the EXACT same piecewise input polynomial v onto uniform L6 as reference
        call tree_uniform(tr_ref6, 6)
        allocate(v_ref(np, tr_ref6%nbox)); v_ref = 0.0_rk
        block
            real(rk) :: v3_in(np, tr_adapt12%nbox, 1), v3_out(np, tr_ref6%nbox, 1)
            v3_in(:, :, 1) = v
            call tree_transfer(tr_adapt12, v3_in, tr_ref6, v3_out, 1)
            v_ref = v3_out(:, :, 1)
        end block
        call adaptive_heat(tr_ref6, v_ref, 1.0_rk, 1.0e-4_rk, 1.0e-12_rk, MOI_CLIP, &
            out_ref, u_ref, st_ref, extra_levels=1, clamp_level=.true.)
        err_inf = 0.0_rk
        do id = 1, out_c%nbox
            if (out_c%child(1, id) /= 0) cycle
            call box_nodes(out_c, id, xn, zn)
            do j = 1, nq
                do i = 1, nq
                    err_inf = max(err_inf, abs(uc(i + nq*(j-1), id) - &
                        tree_eval_pt(out_ref, u_ref, xn(i), zn(j))))
                end do
            end do
        end do
        print '(A,I0,A,ES12.5)', 'POST_CORNER_MREFINE4,maxlev=', tree_max_level(out_c), ',err_vs_ref=', err_inf
        if (tree_max_level(out_c) < 6 .or. err_inf > 5.0e-10_rk) error stop 'mrefine4 accuracy failed'

        ! Also test 5 waves in 1 FGT call (L1/L2 -> L7, extra_levels=5 at eps=1e-14):
        call adaptive_heat(tr_ref6, v_ref, 1.0_rk, 1.0e-4_rk, 1.0e-14_rk, MOI_CLIP, &
            out_ref, u_ref, st_ref, extra_levels=1, clamp_level=.true.)
        call adaptive_heat(tr_adapt12, v, 1.0_rk, 1.0e-4_rk, 1.0e-14_rk, MOI_CLIP, &
            out_c, uc, stc, extra_levels=5, clamp_level=.true.)
        call adaptive_heat(tr_adapt12, v, 1.0_rk, 1.0e-4_rk, 1.0e-14_rk, MOI_FULL, &
            out_f, uf, stf, extra_levels=5, clamp_level=.true.)
        if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK .or. maxval(abs(uc - uf)) > 0.0_rk) &
            error stop 'mrefine5 FULL vs CLIP mismatch'
        err_inf = 0.0_rk
        do id = 1, out_c%nbox
            if (out_c%child(1, id) /= 0) cycle
            call box_nodes(out_c, id, xn, zn)
            do j = 1, nq
                do i = 1, nq
                    err_inf = max(err_inf, abs(uc(i + nq*(j-1), id) - &
                        tree_eval_pt(out_ref, u_ref, xn(i), zn(j))))
                end do
            end do
        end do
        print '(A,I0,A,ES12.5)', 'POST_CORNER_MREFINE5,maxlev=', tree_max_level(out_c), ',err_vs_ref=', err_inf
        if (tree_max_level(out_c) < 7 .or. err_inf > 1.0e-11_rk) error stop 'mrefine5 accuracy failed'

        ! 2e) UNIT_PERIODIC single-root-leaf (nlp=0) in narrow-Gaussian direct/hybrid regimes:
        !     (i) extra_levels=2, delta=2e-4 (npwlevel=3, Step 6 jlev=0 + Step 8 klev=0 periodic images)
        !     (ii) extra_levels=0, tiny delta=5e-9 (direct-only on root leaf without Fourier blow-up)
        block
            type(qtree) :: tr_r0, out_r0, tr_dp_ref, out_dp_ref
            real(rk), allocatable :: vr0(:,:), ur0(:,:), vr_ref(:,:), ur_ref(:,:)
            real(rk) :: v3_0(np, 1, 1)
            real(rk), allocatable :: v3_r(:,:,:)
            allocate(vr0(np, 1))
            call tree_new(tr_r0, 8)
            vr0 = 1.75_rk
            call adaptive_heat(tr_r0, vr0, 0.5_rk, 1.0e-4_rk, 1.0e-10_rk, UNIT_PERIODIC, &
                out_r0, ur0, stc, extra_levels=2)
            if (stc /= ADAPTIVE_OK .or. tree_nleaves(out_r0) /= 1) &
                error stop 'DP root extra_levels=2 const failed'
            if (maxval(abs(ur0(:, 1) - 1.75_rk)) > 1.0e-12_rk) &
                error stop 'DP root extra_levels=2 periodic image sum failed'

            call adaptive_heat(tr_r0, vr0, 0.5_rk, 2.5e-9_rk, 1.0e-12_rk, UNIT_PERIODIC, &
                out_r0, ur0, stc, extra_levels=0)
            if (stc /= ADAPTIVE_OK .or. maxval(abs(ur0(:, 1) - 1.75_rk)) > 1.0e-12_rk) &
                error stop 'DP root tiny-delta direct path failed'

            call box_nodes(tr_r0, 1, xn, zn)
            do j = 1, nq
                do i = 1, nq
                    vr0(i + nq*(j-1), 1) = 1.0_rk + 256.0_rk * &
                        (xn(i)*(1.0_rk - xn(i)))**2 * (zn(j)*(1.0_rk - zn(j)))**2
                end do
            end do
            call tree_uniform(tr_dp_ref, 4)
            allocate(vr_ref(np, tr_dp_ref%nbox), v3_r(np, tr_dp_ref%nbox, 1))
            v3_0(:, :, 1) = vr0
            call tree_transfer(tr_r0, v3_0, tr_dp_ref, v3_r, 1)
            vr_ref = v3_r(:, :, 1)
            call adaptive_heat(tr_dp_ref, vr_ref, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, UNIT_PERIODIC, &
                out_dp_ref, ur_ref, st_ref, extra_levels=1, clamp_level=.true.)
            call adaptive_heat(tr_r0, vr0, 0.5_rk, 1.0e-4_rk, 1.0e-12_rk, UNIT_PERIODIC, &
                out_r0, ur0, stc, extra_levels=5, clamp_level=.true.)
            if (stc /= ADAPTIVE_OK .or. st_ref /= ADAPTIVE_OK) &
                error stop 'DP root extra_levels=5 wave failed'
            err_inf = 0.0_rk
            do id = 1, out_r0%nbox
                if (out_r0%child(1, id) /= 0) cycle
                call box_nodes(out_r0, id, xn, zn)
                do j = 1, nq
                    do i = 1, nq
                        err_inf = max(err_inf, abs(ur0(i + nq*(j-1), id) - &
                            tree_eval_pt(out_dp_ref, ur_ref, xn(i), zn(j))))
                    end do
                end do
            end do
            print '(A,ES12.5)', 'POST_CORNER_DP_ROOT_NARROW,err=', err_inf
            if (err_inf > 5.0e-9_rk) error stop 'DP root extra_levels=5 wave accuracy failed'
        end block

        ! 2f) Multi-scale adaptive input tree (L2 coarse wall leaves + L6 interior spot)
        !     and large max_boxes=262144 compact PW pool test:
        block
            type(qtree) :: tr_ms, out_mc, out_mf
            real(rk), allocatable :: vms(:,:), umc(:,:), umf(:,:)
            real(rk) :: cx_b, cz_b, w_b, dl_s
            call tree_new(tr_ms, 512)
            id = 1
            do while (id <= tr_ms%nbox)
                call box_geom(tr_ms, id, cx_b, cz_b, w_b)
                if (tr_ms%level(id) < 2 .or. (tr_ms%level(id) < 7 .and. &
                    sqrt((cx_b - 0.52_rk)**2 + (cz_b - 0.52_rk)**2) < 0.04_rk + 0.75_rk*w_b)) then
                    call tree_split(tr_ms, id)
                end if
                id = id + 1
            end do
            call tree_balance(tr_ms)
            allocate(vms(np, tr_ms%nbox))
            vms = 1.0_rk
            dl_s = sqrt(4.0_rk * 1.0_rk * 2.5e-5_rk) ! 0.01
            call adaptive_heat(tr_ms, vms, 1.0_rk, 2.5e-5_rk, 1.0e-12_rk, MOI_CLIP, &
                out_mc, umc, stc, max_boxes=262144, extra_levels=1, clamp_level=.true.)
            call adaptive_heat(tr_ms, vms, 1.0_rk, 2.5e-5_rk, 1.0e-12_rk, MOI_FULL, &
                out_mf, umf, stf, max_boxes=262144, extra_levels=1, clamp_level=.true.)
            if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK .or. maxval(abs(umc - umf)) > 0.0_rk) &
                error stop 'multiscale mrefinelev / compact PW pool failed'
            err_inf = 0.0_rk
            do id = 1, out_mc%nbox
                if (out_mc%child(1, id) /= 0) cycle
                call box_nodes(out_mc, id, xn, zn)
                do j = 1, nq
                    do i = 1, nq
                        err_inf = max(err_inf, abs(umc(i + nq*(j-1), id) - &
                            (erf(zn(j) / dl_s) - erfc((1.0_rk - zn(j)) / dl_s))))
                    end do
                end do
            end do
            print '(A,I0,A,ES12.5)', 'POST_CORNER_MULTISCALE_POOL,maxlev=', &
                tree_max_level(out_mc), ',err=', err_inf
            if (tree_max_level(out_mc) < 7 .or. err_inf > 1.0e-10_rk) &
                error stop 'multiscale wall refinement truncated'
        end block

        ! 2g) Root-box Fourier regime (npwlevel=0, delta > delta_c) off-center seam-hugging
        !     tree: right seam x=1^- stays fine while left seam x=0^+ coarsens -> Step 10
        !     MUST pass iperiod0=1 to maintain periodic 2:1 balance and 0 ULP quadrant symmetry.
        block
            type(qtree) :: tr_rf, out_rc, out_rf, out_dp
            real(rk), allocatable :: vrf(:,:), urc(:,:), urf(:,:), udp(:,:)
            real(rk) :: cx_b, cz_b, w_b, dx_p
            integer :: stdp
            call tree_new(tr_rf, 1024)
            id = 1
            do while (id <= tr_rf%nbox)
                call box_geom(tr_rf, id, cx_b, cz_b, w_b)
                if (tr_rf%level(id) < 2 .or. (tr_rf%level(id) < 5 .and. &
                    cx_b > 0.80_rk .and. abs(cz_b - 0.50_rk) < 0.20_rk)) then
                    call tree_split(tr_rf, id)
                end if
                id = id + 1
            end do
            call tree_balance(tr_rf)
            allocate(vrf(np, tr_rf%nbox)); vrf = 0.0_rk
            do id = 1, tr_rf%nbox
                if (tr_rf%child(1, id) /= 0) cycle
                call box_nodes(tr_rf, id, xn, zn)
                do j = 1, nq
                    do i = 1, nq
                        dx_p = xn(i) - 0.94_rk - nint(xn(i) - 0.94_rk)
                        vrf(i + nq*(j-1), id) = exp(-(dx_p*dx_p) / 0.0020_rk) * sin(pi * zn(j))
                    end do
                end do
            end do
            ! delta = 4*1*0.0025 = 0.01 => dcutoff = sqrt(0.01*log(1e12)) = 0.526 > 0.5 => npwlevel = 1 -> 0!
            call adaptive_heat(tr_rf, vrf, 1.0_rk, 0.0025_rk, 1.0e-12_rk, MOI_CLIP, &
                out_rc, urc, stc, max_boxes=65536, extra_levels=2, clamp_level=.true.)
            call adaptive_heat(tr_rf, vrf, 1.0_rk, 0.0025_rk, 1.0e-12_rk, MOI_FULL, &
                out_rf, urf, stf, max_boxes=65536, extra_levels=2, clamp_level=.true.)
            call adaptive_heat(tr_rf, vrf, 1.0_rk, 0.0025_rk, 1.0e-12_rk, UNIT_PERIODIC, &
                out_dp, udp, stdp, max_boxes=65536, extra_levels=2, clamp_level=.true.)
            if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK .or. stdp /= ADAPTIVE_OK) &
                error stop 'root-Fourier off-center seam 2:1 balance failed'
            if (.not. tree_valid(out_rc, .false.) .or. .not. tree_valid(out_dp, .true.)) &
                error stop 'root-Fourier output violated periodic 2:1 balance'
            if (tree_nleaves(out_rc) /= tree_nleaves(out_rf) .or. maxval(abs(urc - urf)) > 0.0_rk) &
                error stop 'root-Fourier MOI_CLIP vs MOI_FULL quadrant isomorphism broken'
            print '(A,I0)', 'POST_CORNER_ROOTPW_SEAM_BAL,leaves=', tree_nleaves(out_rc)
        end block

        ! 2h) Unclamped capacity honesty when k == mrefinelev coincides with jlev == nlevels:
        block
            type(qtree) :: tr_u2, out_u2
            real(rk), allocatable :: vu2(:,:), uu2(:,:)
            call tree_uniform(tr_u2, 2)
            allocate(vu2(np, tr_u2%nbox)); vu2 = 0.0_rk
            do id = 1, tr_u2%nbox
                if (tr_u2%child(1, id) /= 0) cycle
                call box_nodes(tr_u2, id, xn, zn)
                do j = 1, nq
                    do i = 1, nq
                        vu2(i + nq*(j-1), id) = exp(-((xn(i)-0.5_rk)**2 + (zn(j)-0.5_rk)**2) / 1.0e-5_rk) &
                            * sin(pi * zn(j))
                    end do
                end do
            end do
            call adaptive_heat(tr_u2, vu2, 1.0_rk, 1.0e-6_rk, 1.0e-12_rk, MOI_CLIP, &
                out_u2, uu2, stc, max_boxes=16384, extra_levels=3, clamp_level=.false.)
            print '(A,I0)', 'POST_CORNER_UNCLAMP_WAVECAP,status=', stc
            if (stc /= ADAPTIVE_CAPACITY) &
                error stop 'unclamped k==mrefinelev at jlev==nlevels failed to return ADAPTIVE_CAPACITY'
        end block
    end subroutine test_capacity_and_corners

    ! 3. Periodic x-wrapping, z-clamping, and seam-straddling box evaluation
    subroutine test_tree_periodicity_and_seam_box()
        type(qtree) :: tr
        real(rk), allocatable :: v(:,:)
        real(rk) :: pts_x(9), pts_z(4), err_pt, err_per, err_box, box_out(nq,nq), box_ex(nq,nq)
        real(rk) :: x(nq), z(nq), cx, cz, w, x_ref, z_ref
        integer :: i, j

        call tree_uniform(tr, 5)
        allocate(v(np, tr%nbox)); v = 0.0_rk
        call tree_sample(tr, per_wave, v)

        pts_x = [-2.35_rk, -1.0_rk, -0.23_rk, -1.0e-17_rk, 0.0_rk, &
                 1.0_rk - 1.0e-15_rk, 1.0_rk, 1.17_rk, 2.35_rk]
        pts_z = [-1.0e-14_rk, 0.0_rk, 0.37_rk, 1.0_rk + 1.0e-14_rk]
        err_pt = 0.0_rk
        err_per = 0.0_rk
        do j = 1, size(pts_z)
            z_ref = min(1.0_rk, max(0.0_rk, pts_z(j)))
            do i = 1, size(pts_x)
                x_ref = modulo(pts_x(i), 1.0_rk)
                if (x_ref >= 1.0_rk .or. x_ref < 0.0_rk) x_ref = 0.0_rk
                err_per = max(err_per, abs(tree_eval_pt(tr, v, pts_x(i), pts_z(j)) - &
                    tree_eval_pt(tr, v, x_ref, z_ref)))
                err_pt = max(err_pt, abs(tree_eval_pt(tr, v, pts_x(i), pts_z(j)) - &
                    per_wave(pts_x(i), z_ref)))
            end do
        end do
        print '(A,ES12.5,A,ES12.5)', 'POST_EVAL_PT_MAXERR,', err_pt, ',per_inv=', err_per
        if (err_per > 1.0e-14_rk .or. err_pt > 2.0e-11_rk) &
            error stop 'periodic/clamped tree_eval_pt failed'

        ! Seam-straddling box cx=0.01, w=0.05 and internal-boundary-straddling box cx=0.0625, w=0.04
        cx = 0.01_rk; cz = 0.37_rk; w = 0.05_rk
        call tree_eval_box(tr, v, cx, cz, w, box_out)
        x = cx + 0.5_rk*w*snode; z = cz + 0.5_rk*w*snode
        do j = 1, nq
            do i = 1, nq
                box_ex(i, j) = per_wave(x(i), z(j))
            end do
        end do
        err_box = maxval(abs(box_out - box_ex))
        print '(A,ES12.5)', 'POST_EVAL_BOX_SEAM_ERR,', err_box
        if (err_box > 1.0e-11_rk) error stop 'seam-straddling tree_eval_box failed'

        cx = 0.0625_rk; cz = 0.5_rk; w = 0.04_rk
        call tree_eval_box(tr, v, cx, cz, w, box_out)
        x = cx + 0.5_rk*w*snode; z = cz + 0.5_rk*w*snode
        do j = 1, nq
            do i = 1, nq
                box_ex(i, j) = per_wave(x(i), z(j))
            end do
        end do
        if (maxval(abs(box_out - box_ex)) > 1.0e-11_rk) error stop 'edge-straddling tree_eval_box failed'
    end subroutine test_tree_periodicity_and_seam_box

    ! 4. Full parameter-space stress test across delta -> 0, hybrid, npwlevel=1->0 critical transition, and delta ~ O(1)
    subroutine test_parameter_space_regimes()
        ! delta = 4*d*s; at eps=1e-12, log(1/eps) = 27.6310211159.
        ! boxsize(2) = 0.5 => dcutoff = 0.5 at delta_c = 0.25 / 27.6310211159 = 9.0478016e-3 (d*s = 2.26195e-3).
        real(rk), parameter :: ds_list(8) = [ &
            1.0e-7_rk,   & ! extreme narrow direct-only (delta = 4e-7, npw=0)
            5.0e-6_rk,   & ! narrow near-field / finest PW (npwlev=6)
            2.0e-4_rk,   & ! standard multi-level PW + near-field (npwlev=3)
            2.25e-3_rk,  & ! right AT lower edge of promotion (delta=9.00e-3 < delta_c => npwlev=2!)
            2.27e-3_rk,  & ! right AT upper edge of promotion (delta=9.08e-3 > delta_c => npwlev=1->0!)
            9.0e-3_rk,   & ! medium root Fourier (delta = 3.60e-2, npwlev=0)
            5.0e-2_rk,   & ! wide root Fourier (delta = 0.2)
            2.5e-1_rk    & ! extreme O(1) wide root Fourier (delta = 1.0)
        ]
        type(qtree) :: tin, tc, tf
        type(adaptive_stats) :: qc, qf
        real(rk), allocatable :: v(:,:), uc(:,:), uf(:,:)
        real(rk) :: err_inf, wall_res, j0, j1, j2, l2_in, linf_in, l2_out, linf_out
        integer :: k, stc, stf

        ! Verify 1-wave ceiling honesty on L4 (needs L6 at ds=1e-7, eps=1e-12):
        call tree_uniform(tin, 4)
        allocate(v(np, tin%nbox)); v = 0.0_rk
        call tree_sample(tin, per_wave, v)
        call adaptive_heat(tin, v, 1.0_rk, 1.0e-7_rk, 1.0e-12_rk, MOI_CLIP, tc, uc, stc)
        if (stc /= ADAPTIVE_CAPACITY) error stop 'L4 ds=1e-7 extra_levels=1 must signal ADAPTIVE_CAPACITY'
        call adaptive_heat(tin, v, 1.0_rk, 1.0e-7_rk, 1.0e-12_rk, MOI_CLIP, tc, uc, stc, extra_levels=2)
        if (stc /= ADAPTIVE_OK .or. tree_max_level(tc) /= 6) error stop 'L4 extra_levels=2 failed'

        ! Now sweep all 8 regimes from L5 with default extra_levels=1:
        call tree_uniform(tin, 5)
        deallocate(v); allocate(v(np, tin%nbox)); v = 0.0_rk
        call tree_sample(tin, per_wave, v)
        call tree_norms(tin, v, l2_in, linf_in)

        do k = 1, size(ds_list)
            call adaptive_heat(tin, v, 1.0_rk, ds_list(k), 1.0e-12_rk, MOI_CLIP, tc, uc, stc, qc)
            call adaptive_heat(tin, v, 1.0_rk, ds_list(k), 1.0e-12_rk, MOI_FULL, tf, uf, stf, qf)
            if (stc /= ADAPTIVE_OK .or. stf /= ADAPTIVE_OK) error stop 'regime stress failed'
            if (tc%nbox /= tf%nbox .or. maxval(abs(uc - uf)) > 1.0e-14_rk) &
                error stop 'regime FULL vs CLIP mismatch'

            err_inf = max_per_wave_err(tc, uc, ds_list(k))
            call check_wall_and_seam_derivs(tc, uc, wall_res, j0, j1, j2)
            call tree_norms(tc, uc, l2_out, linf_out)
            if (l2_out > l2_in * (1.0_rk + 1.0e-13_rk) .or. linf_out > linf_in * (1.0_rk + 1.0e-13_rk)) &
                error stop 'regime stress violated dissipation'

            write(*, '("REGIME_STRESS,",I0,",delta=",ES10.3,",npwlev=",I0,",npw=",I0,' // &
                     '",nleaf=",I0,",err=",ES10.3,",wall=",ES10.3,",seam_d012=",3(ES10.3,:,","))') &
                k, 4.0_rk*ds_list(k), qc%meta(2), qc%meta(3), tree_nleaves(tc), &
                err_inf, wall_res, j0, j1, j2

            if (err_inf > 2.0e-11_rk) error stop 'regime accuracy > 2e-11'
            if (wall_res > 1.0e-12_rk) error stop 'regime wall residual > 1e-12'
            if (j0 > 1.0e-10_rk .or. j1 > 5.0e-7_rk .or. j2 > 2.0e-4_rk) &
                error stop 'regime cross-seam C2 continuity failed'
        end do
    end subroutine test_parameter_space_regimes

    ! 5. Repeated 80-call memory leak / state-isolation test & moi_native compatibility check
    subroutine test_memory_and_native_compat()
        type(qtree) :: tin, tc, tn
        type(adaptive_stats) :: qa
        type(native_stats) :: qn
        real(rk), allocatable :: v(:,:), uc(:,:), un(:,:), u_first(:,:)
        integer :: it, st1, st2

        call tree_uniform(tin, 4)
        allocate(v(np, tin%nbox)); v = 0.0_rk
        call tree_sample(tin, per_wave, v)

        call adaptive_heat(tin, v, 0.5_rk, 4.0e-4_rk, 1.0e-10_rk, MOI_CLIP, tc, u_first, st1, qa)
        call native_heat(tin, v, 0.5_rk, 4.0e-4_rk, 1.0e-10_rk, NATIVE_CLIP, tn, un, st2, qn)
        if (st1 /= ADAPTIVE_OK .or. st2 /= NATIVE_OK) error stop 'compat call failed'
        if (tc%nbox /= tn%nbox .or. maxval(abs(u_first - un)) > 0.0_rk) &
            error stop 'moi_native vs moi_adaptive bitwise mismatch'
        if (any(qa%work /= qn%work) .or. qa%calls /= qn%calls) &
            error stop 'moi_native stats mismatch'

        do it = 1, 80
            call adaptive_heat(tin, v, 0.5_rk, 4.0e-4_rk, 1.0e-10_rk, MOI_CLIP, tc, uc, st1)
            if (st1 /= ADAPTIVE_OK .or. maxval(abs(uc - u_first)) > 0.0_rk) &
                error stop 'repeated loop state drift'
        end do
    end subroutine test_memory_and_native_compat

    ! --- Helpers ---
    real(rk) function plume_exact(x, z, t_elap) result(val)
        real(rk), intent(in) :: x, z, t_elap
        real(rk), parameter :: s0 = 5.0e-4_rk
        real(rk) :: tau, x0, z0, gx, gz, xw
        integer :: mx, mz
        xw = modulo(x, 1.0_rk)
        tau = s0 + t_elap
        x0 = 0.37_rk; z0 = 0.42_rk
        gx = 0.0_rk
        do mx = -4, 4
            gx = gx + exp(-(xw - x0 - real(mx, rk))**2 / (4.0_rk * tau))
        end do
        gz = 0.0_rk
        do mz = -4, 4
            gz = gz + exp(-(z - z0 - 2.0_rk*real(mz, rk))**2 / (4.0_rk * tau)) &
                    - exp(-(z + z0 - 2.0_rk*real(mz, rk))**2 / (4.0_rk * tau))
        end do
        val = gx * gz / (4.0_rk * pi * tau) * 0.02_rk
    end function plume_exact

    real(rk) function plume_init(x, z)
        real(rk), intent(in) :: x, z
        plume_init = plume_exact(x, z, 0.0_rk)
    end function plume_init

    subroutine build_plume_tree(t)
        type(qtree), intent(out) :: t
        integer :: id, i, j
        real(rk) :: xn(nq), zn(nq), vals(nq, nq)
        call tree_new(t, 16000)
        id = 1
        do while (id <= t%nbox)
            if (t%level(id) < 3) then
                call tree_split(t, id)
            else if (t%level(id) < 7) then
                call box_nodes(t, id, xn, zn)
                do j = 1, nq
                    do i = 1, nq
                        vals(i, j) = plume_init(xn(i), zn(j))
                    end do
                end do
                if (tail2d(vals) > 1.0e-11_rk) call tree_split(t, id)
            end if
            id = id + 1
        end do
        call tree_balance(t)
    end subroutine build_plume_tree

    real(rk) function max_plume_err(t, fld, t_elap) result(emx)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: fld(:,:), t_elap
        integer :: id, i, j
        real(rk) :: xn(nq), zn(nq)
        emx = 0.0_rk
        do id = 1, t%nbox
            if (t%child(1, id) /= 0) cycle
            call box_nodes(t, id, xn, zn)
            do j = 1, nq
                do i = 1, nq
                    emx = max(emx, abs(fld(i + nq*(j-1), id) - plume_exact(xn(i), zn(j), t_elap)))
                end do
            end do
        end do
    end function max_plume_err

    real(rk) function sharp_wave(x, z)
        real(rk), intent(in) :: x, z
        sharp_wave = cos(12.0_rk*pi*x) * sin(9.0_rk*pi*z)
    end function sharp_wave

    real(rk) function per_wave(x, z)
        real(rk), intent(in) :: x, z
        per_wave = (cos(6.0_rk*pi*x) + 0.4_rk*sin(4.0_rk*pi*x)) * sin(pi*z)
    end function per_wave

    real(rk) function max_per_wave_err(t, fld, ds_val) result(emx)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: fld(:,:), ds_val
        integer :: id, i, j
        real(rk) :: xn(nq), zn(nq), ex
        emx = 0.0_rk
        do id = 1, t%nbox
            if (t%child(1, id) /= 0) cycle
            call box_nodes(t, id, xn, zn)
            do j = 1, nq
                do i = 1, nq
                    ex = (exp(-37.0_rk*pi*pi*ds_val)*cos(6.0_rk*pi*xn(i)) + &
                          0.4_rk*exp(-17.0_rk*pi*pi*ds_val)*sin(4.0_rk*pi*xn(i))) * sin(pi*zn(j))
                    emx = max(emx, abs(fld(i + nq*(j-1), id) - ex))
                end do
            end do
        end do
    end function max_per_wave_err

    ! Evaluate wall traces and C^0, C^1, C^2 x-derivative jumps across x=0^+ vs x=1^-
    subroutine check_wall_and_seam_derivs(t, fld, wall_res, j0, j1, j2)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: fld(:,:)
        real(rk), intent(out) :: wall_res, j0, j1, j2
        integer :: m, b_lo, b_hi
        real(rk) :: s, zq, xq, u_lo, ux_lo, uxx_lo, u_hi, ux_hi, uxx_hi

        wall_res = 0.0_rk; j0 = 0.0_rk; j1 = 0.0_rk; j2 = 0.0_rk
        do m = 1, 64
            xq = (real(m, rk) - 0.5_rk) / 64.0_rk
            wall_res = max(wall_res, abs(tree_eval_pt(t, fld, xq, 0.0_rk)), &
                abs(tree_eval_pt(t, fld, xq, 1.0_rk)))

            zq = (real(m, rk) - 0.5_rk) / 64.0_rk
            b_lo = tree_leaf_at(t, 0.0_rk, zq)
            b_hi = tree_leaf_at(t, 1.0_rk - spacing(1.0_rk), zq)
            s = -1.0_rk
            call leaf_x_jet(t, fld, b_lo, s, zq, u_lo, ux_lo, uxx_lo)
            s = 1.0_rk
            call leaf_x_jet(t, fld, b_hi, s, zq, u_hi, ux_hi, uxx_hi)
            j0 = max(j0, abs(u_lo - u_hi))
            j1 = max(j1, abs(ux_lo - ux_hi))
            j2 = max(j2, abs(uxx_lo - uxx_hi))
        end do
    end subroutine check_wall_and_seam_derivs

    subroutine leaf_x_jet(t, fld, b, xi_edge, zq, u0, ux, uxx)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: fld(:,:), xi_edge, zq
        integer, intent(in) :: b
        real(rk), intent(out) :: u0, ux, uxx
        real(rk) :: cx, cz, w, zeta, mz(1, nq), v88(nq, nq), fx(nq), c(0:nq-1)
        real(rk) :: tk(0:nq-1), dtk(0:nq-1), d2tk(0:nq-1), sgn
        integer :: k
        call box_geom(t, b, cx, cz, w)
        zeta = max(-1.0_rk, min(1.0_rk, 2.0_rk*(zq - cz)/w))
        call interp_matrix([zeta], mz)
        v88 = reshape(fld(:, b), [nq, nq])
        fx = matmul(v88, mz(1, :))
        c = matmul(v2c, fx)
        do k = 0, nq - 1
            sgn = xi_edge**k
            tk(k) = sgn
            if (k == 0) then
                dtk(k) = 0.0_rk
            else
                dtk(k) = (xi_edge**(k - 1)) * real(k*k, rk)
            end if
            d2tk(k) = sgn * real(k*k*(k*k - 1), rk) / 3.0_rk
        end do
        u0 = dot_product(c, tk)
        ux = dot_product(c, dtk) * (2.0_rk / w)
        uxx = dot_product(c, d2tk) * (4.0_rk / (w*w))
    end subroutine leaf_x_jet

end program adversarial_stress
