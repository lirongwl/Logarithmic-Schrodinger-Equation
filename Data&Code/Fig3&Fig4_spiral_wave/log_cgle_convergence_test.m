function log_cgle_convergence_test()
% LOG_CGLE_CONVERGENCE_TEST
% Multi-time spatial and temporal convergence tests for the 2D Log-CGLE.
%
% Equation:
%   A_t = alpha*Laplace(A)
%         + A*(beta*log|A| + gamma*(log|A|)^2)
%
% Domain: [-L/2,L/2]^2
% Boundary conditions: homogeneous Neumann
%
% All tests use the same continuous initial condition as Figs. 3–4:
%   A0 = a0*tanh(r/xi)*exp(i*theta), A0(0,0)=0
%
% Note: The coordinate-mapped Neumann-compatible initial condition is
% no longer used.
%
% Outputs:
%   1. Temporal and spatial error CSV files
%   2. Vortex-core mask-threshold sensitivity CSV file
%   3. Markdown summary tables
%   4. PNG/PDF figures
%   5. Verifiable full-snapshot caches and summary data

    clc;
    close all;

    %% ==================== 0. Output directories ====================
    % Use a new directory to avoid mixing these results with those from
    % the previous compatible initial condition.
    out_dir = fullfile(pwd, 'convergence_results_radial_v2');
    cache_dir = fullfile(out_dir, 'cache');
    tab_dir = fullfile(out_dir, 'tables');
    fig_dir = fullfile(out_dir, 'figures');

    ensure_dir(out_dir);
    ensure_dir(cache_dir);
    ensure_dir(tab_dir);
    ensure_dir(fig_dir);

    log_file = fullfile(out_dir, 'run_console_log.txt');
    diary off;
    if exist(log_file, 'file')
        delete(log_file);
    end
    diary(log_file);
    cleanup_diary = onCleanup(@() diary('off')); %#ok<NASGU>

    %% ==================== 1. Parameters and initial condition ====================
    alpha = 1.0 + 1.0i;
    beta  = -2.0 + 2.0i;
    gamma = 4.0 - 0.6i;

    L = 30.0;
    xi = 1.5;

    % Far-field initial amplitude, identical to Figs. 3–4.
    a0 = 1.0;

    % Common baseline threshold for temporal and spatial convergence tests.
    core_tol = 1e-16;

    t_snap = [10, 25, 50, 75, 100, 150, 200, 300];
    T_end = t_snap(end);
    n_snap = numel(t_snap);

    assert(real(alpha) > 0, 'Re(alpha) must be positive.');
    assert(all(diff(t_snap) > 0) && t_snap(1) > 0, ...
        'Snapshot times must be strictly increasing and positive.');

    fprintf('============================================================\n');
    fprintf('  Log-CGLE: convergence and long-time sensitivity tests\n');
    fprintf('============================================================\n');
    fprintf('  alpha = %.3f %+.3fi\n', real(alpha), imag(alpha));
    fprintf('  beta  = %.3f %+.3fi\n', real(beta), imag(beta));
    fprintf('  gamma = %.3f %+.3fi\n', real(gamma), imag(gamma));
    fprintf('  L = %.1f, xi = %.2f, a0 = %.2f\n', L, xi, a0);
    fprintf('  Initial condition: a0*tanh(r/xi)*exp(i*theta), zero at origin\n');
    fprintf('  Baseline mask threshold: %.0e\n', core_tol);
    fprintf('  Snapshot times: [%s]\n', num2str(t_snap));
    fprintf('  Output directory: %s\n', out_dir);
    fprintf('============================================================\n\n');

    %% ==================== 2. Temporal convergence test ====================
    M_time = 256;
    dt_list = [0.04, 0.02, 0.01, 0.005];
    dt_ref = 0.00125;
    dt_all = [dt_list, dt_ref];
    n_dt = numel(dt_list);

    fprintf('>>> [1/5] Temporal test: %dx%d grid, T=%.0f\n', ...
        M_time+1, M_time+1, T_end);

    A0_time = build_spiral(M_time, L, a0, xi);
    snaps_time = cell(numel(dt_all), 1);

    for k = 1:numel(dt_all)
        dt_cur = dt_all(k);
        tag = safe_tag(sprintf('time_M%d_dt%.8g', M_time, dt_cur));
        cfile = fullfile(cache_dir, [tag, '.mat']);

        snaps_time{k} = run_or_load_snapshots( ...
            cfile, A0_time, M_time, L, dt_cur, t_snap, ...
            alpha, beta, gamma, ...
            sprintf('Time dt=%.6g', dt_cur), core_tol);
    end

    A_ref_time_all = snaps_time{end};
    time_metrics = init_metric_struct(n_dt, n_snap);

    for s = 1:n_snap
        A_ref = A_ref_time_all(:, :, s);
        for k = 1:n_dt
            A_num = snaps_time{k}(:, :, s);
            A_next = snaps_time{k+1}(:, :, s);

            time_metrics(k, s) = compute_four_metrics( ...
                A_num, A_ref, A_next, L, M_time);
        end
    end

    % Compute orders using errors relative to the same reference solution.
    % Do not use a simple log2 order for adjacent differences without
    % uniform step halving.
    time_orders = compute_orders_matrix(time_metrics, dt_list);

    print_metric_summary_console( ...
        'Time-step test', t_snap, dt_list, ...
        time_metrics, time_orders, []);

    %% ==================== 3. Spatial convergence test ====================
    dt_space = 0.002;
    M_list = [64, 128, 256];
    M_ref = 512;
    M_all = [M_list, M_ref];

    dx_list = L ./ M_list;
    n_M = numel(M_list);

    fprintf('>>> [2/5] Spatial test: dt=%.4f, reference grid %dx%d\n', ...
        dt_space, M_ref+1, M_ref+1);

    snaps_space = cell(numel(M_all), 1);

    for k = 1:numel(M_all)
        M_cur = M_all(k);
        A0_cur = build_spiral(M_cur, L, a0, xi);

        tag = safe_tag(sprintf( ...
            'space_M%d_dt%.8g', M_cur, dt_space));
        cfile = fullfile(cache_dir, [tag, '.mat']);

        snaps_space{k} = run_or_load_snapshots( ...
            cfile, A0_cur, M_cur, L, dt_space, t_snap, ...
            alpha, beta, gamma, ...
            sprintf('Space %dx%d', M_cur+1, M_cur+1), core_tol);
    end

    A_ref_space_all = snaps_space{end};
    space_metrics = init_metric_struct(n_M, n_snap);

    for s = 1:n_snap
        A_ref_full = A_ref_space_all(:, :, s);

        for k = 1:n_M
            M_cur = M_list(k);
            M_next = M_all(k+1);

            stride_ref = M_ref / M_cur;
            stride_next = M_next / M_cur;

            assert(stride_ref == round(stride_ref), ...
                'The reference grid must be strictly nested with the test grid.');
            assert(stride_next == round(stride_next), ...
                'Adjacent grids must be strictly nested.');

            A_num = snaps_space{k}(:, :, s);
            A_ref = A_ref_full( ...
                1:stride_ref:end, 1:stride_ref:end);
            A_next = snaps_space{k+1}( ...
                1:stride_next:end, 1:stride_next:end, s);

            space_metrics(k, s) = compute_four_metrics( ...
                A_num, A_ref, A_next, L, M_cur);
        end
    end

    space_orders = compute_orders_matrix(space_metrics, dx_list);

    print_metric_summary_console( ...
        'Spatial-grid test', t_snap, dx_list, ...
        space_metrics, space_orders, M_list);

    %% ==================== 4. Mask-threshold sensitivity ====================
    fprintf('>>> [3/5] Vortex-core mask-threshold sensitivity test\n');

    tol_list = [1e-300, 1e-16, 1e-12, 1e-8];
    t_sing = [10, 100, 300];
    M_sing = 256;
    dt_sing = 0.005;

    A0_sing = build_spiral(M_sing, L, a0, xi);
    snaps_tol = cell(numel(tol_list), 1);

    for k = 1:numel(tol_list)
        tol_cur = tol_list(k);

        tag = safe_tag(sprintf( ...
            'core_M%d_dt%.8g_tol%.0e', M_sing, dt_sing, tol_cur));
        cfile = fullfile(cache_dir, [tag, '.mat']);

        snaps_tol{k} = run_or_load_snapshots( ...
            cfile, A0_sing, M_sing, L, dt_sing, t_sing, ...
            alpha, beta, gamma, ...
            sprintf('CoreTol=%.0e', tol_cur), tol_cur);
    end

    sing_rows = compute_singularity_table( ...
        snaps_tol, tol_list, t_sing, L, M_sing);

    %% ==================== 5. Export data ====================
    fprintf('\n>>> [4/5] Exporting CSV, Markdown, and summary MAT files\n');

    export_time_csv( ...
        fullfile(tab_dir, 'temporal_convergence_all_times.csv'), ...
        t_snap, M_time, dt_list, dt_all, ...
        time_metrics, time_orders);

    export_space_csv( ...
        fullfile(tab_dir, 'spatial_convergence_all_times.csv'), ...
        t_snap, dt_space, M_list, M_all, dx_list, ...
        space_metrics, space_orders);

    export_singularity_csv( ...
        fullfile(tab_dir, 'core_singularity_sensitivity.csv'), ...
        sing_rows);

    export_reviewer_markdown( ...
        fullfile(tab_dir, 'reviewer_reply_tables.md'), ...
        alpha, beta, gamma, L, a0, xi, core_tol, t_snap, ...
        M_time, dt_list, dt_ref, time_metrics, time_orders, ...
        dt_space, M_list, M_ref, dx_list, ...
        space_metrics, space_orders, sing_rows);

    save(fullfile(out_dir, 'convergence_summary_data.mat'), ...
        'alpha', 'beta', 'gamma', 'L', 'a0', 'xi', ...
        'core_tol', 't_snap', ...
        'M_time', 'dt_list', 'dt_ref', 'dt_all', ...
        'time_metrics', 'time_orders', ...
        'dt_space', 'M_list', 'M_ref', 'M_all', 'dx_list', ...
        'space_metrics', 'space_orders', ...
        'M_sing', 'dt_sing', 'tol_list', 't_sing', 'sing_rows');

    %% ==================== 6. Plotting ====================
    fprintf('>>> [5/5] Exporting PNG/PDF figures\n');

    space_labels = arrayfun( ...
        @(m, mn) sprintf('%dx%d; next %dx%d', ...
        m+1, m+1, mn+1, mn+1), ...
        M_list, M_all(2:end), 'UniformOutput', false);

    plot_four_metrics_vs_time( ...
        t_snap, space_metrics, space_labels, ...
        sprintf('Spatial refinement: reference %dx%d, dt = %.4f', ...
        M_ref+1, M_ref+1, dt_space), ...
        fullfile(fig_dir, 'fig1_spatial_4metrics_vs_time'));

    time_labels = arrayfun( ...
        @(d, dn) sprintf('dt = %.4g; next %.4g', d, dn), ...
        dt_list, dt_all(2:end), 'UniformOutput', false);

    plot_four_metrics_vs_time( ...
        t_snap, time_metrics, time_labels, ...
        sprintf('Temporal refinement: %dx%d grid, reference dt = %.5f', ...
        M_time+1, M_time+1, dt_ref), ...
        fullfile(fig_dir, 'fig2_temporal_4metrics_vs_time'));

    plot_loglog_convergence_orders( ...
        t_snap, dt_list, time_metrics, dx_list, space_metrics, ...
        fullfile(fig_dir, 'fig3_spatiotemporal_loglog_orders'));

    plot_multitime_spiral_comparison( ...
        t_snap, snaps_space{end-1}, snaps_space{end}, ...
        M_list(end), M_ref, L, ...
        fullfile(fig_dir, 'fig4_spiral_evolution_and_grid_diff'));

    fprintf('\n============================================================\n');
    fprintf('  All tasks completed.\n');
    fprintf('  Tables: %s\n', tab_dir);
    fprintf('  Figures: %s\n', fig_dir);
    fprintf('  Cache: %s\n', cache_dir);
    fprintf('  Note: Update the manuscript using these recomputed results.\n');
    fprintf('============================================================\n');
end

%% =========================================================================
% Initial condition: same radial single-spiral initial condition as Figs. 3–4
%
% ndgrid convention:
%   The first dimension is x and the second dimension is y.
% Transpose during plotting to match the row-column convention of imagesc.
%% =========================================================================
function A0 = build_spiral(M, L, a0, xi)
    x = linspace(-L/2, L/2, M+1);
    [X, Y] = ndgrid(x, x);

    r = hypot(X, Y);
    theta = atan2(Y, X);

    A0 = a0 .* tanh(r ./ xi) .* exp(1i .* theta);
    A0(r == 0) = 0;
end

%% =========================================================================
% Second-order Strang splitting:
%   linear half-step -> nonlinear full-step -> linear half-step
% Adjacent linear half-steps are combined inside each interval.
%% =========================================================================
function A_snaps = solve_log_cgle_strang_snapshots( ...
    A0, M, L, dt, t_snap, alpha, beta, gamma, label_str, core_tol)

    if nargin < 10 || isempty(core_tol)
        core_tol = 1e-16;
    end

    assert(dt > 0 && isfinite(dt), 'dt must be positive and finite.');

    % Check all snapshot intervals before starting the long simulation.
    intervals = diff([0, t_snap(:).']);
    n_steps = round(intervals / dt);
    time_tol = 1e-10 * max(1, max(t_snap));

    assert(all(n_steps >= 1) && ...
        all(abs(n_steps .* dt - intervals) <= time_tol), ...
        'All snapshot intervals must be divisible by dt.');

    k_vec = [0:M, -M+1:-1] * (pi/L);
    [KX, KY] = ndgrid(k_vec, k_vec);
    K2 = KX.^2 + KY.^2;

    E_half = exp(-alpha .* K2 .* (dt/2));
    E_full = exp(-alpha .* K2 .* dt);

    n_snap = numel(t_snap);
    A_snaps = complex(zeros(M+1, M+1, n_snap));
    A_curr = A0;
    wall_clock = tic;

    for s = 1:n_snap
        N_seg = n_steps(s);

        A_curr = linear_step_dct1(A_curr, E_half, M);

        for n = 1:N_seg
            A_curr = exact_log_nonlinear( ...
                A_curr, dt, beta, gamma, core_tol);

            if n < N_seg
                A_curr = linear_step_dct1(A_curr, E_full, M);
            else
                A_curr = linear_step_dct1(A_curr, E_half, M);
            end
        end

        if any(~isfinite(A_curr(:)))
            error('[%s] Nonfinite field values detected at t=%.6g.', ...
                label_str, t_snap(s));
        end

        A_snaps(:, :, s) = A_curr;

        fprintf('    [%s] t=%6.1f, elapsed %8.1f s\n', ...
            label_str, t_snap(s), toc(wall_clock));
    end
end

%% =========================================================================
% Even-extension FFT implementation of the DCT-I Neumann spectral
% linear step
%% =========================================================================
function A_new = linear_step_dct1(A, E_prop, M)
    A_ext = [ ...
        A,              A(:, M:-1:2); ...
        A(M:-1:2, :),   A(M:-1:2, M:-1:2)];

    A_ext = ifft2(fft2(A_ext) .* E_prop);
    A_new = A_ext(1:M+1, 1:M+1);
end

%% =========================================================================
% Closed-form integration of the logarithmic nonlinear substep
%% =========================================================================
function A_new = exact_log_nonlinear(A, dt, beta, gamma, core_tol)
    if nargin < 5 || isempty(core_tol)
        core_tol = 1e-16;
    end

    br = real(beta);
    bi = imag(beta);
    gr = real(gamma);
    gi = imag(gamma);

    mag = abs(A);
    A_new = complex(zeros(size(A)));

    mask = mag > core_tol;
    if ~any(mask(:))
        return;
    end

    A_act = A(mask);
    mag_act = mag(mask);
    l0 = log(mag_act);

    % V = (exp(br*dt)-1)/br, including the continuous limit at br=0.
    z = br * dt;
    if abs(z) < 1e-6
        V = dt * (1 + (z/2) * ...
            (1 + (z/3) * (1 + (z/4) * (1 + z/5))));
    else
        V = expm1(z) / br;
    end

    w = gr .* V .* l0;
    Q = 1 - w;

    if any(Q <= 0) || any(~isfinite(Q))
        error(['The nonlinear-substep denominator Q is nonpositive or ', ...
            'nonfinite; check the amplitude, parameters, and time step.']);
    end

    % l(dt)-l0.
    dl = l0 .* (br*V + w) ./ Q;

    f1 = zeros(size(w));
    f2 = zeros(size(w));
    idx_small = abs(w) < 1e-2;

    if any(idx_small)
        ws = w(idx_small);

        f1(idx_small) = 1 + ws .* ( ...
            1/2 + ws .* ( ...
            1/3 + ws .* ( ...
            1/4 + ws .* ( ...
            1/5 + ws .* ( ...
            1/6 + ws .* ( ...
            1/7 + ws .* (1/8 + ws/9)))))));

        f2(idx_small) = 1/2 + ws .* ( ...
            2/3 + ws .* ( ...
            3/4 + ws .* ( ...
            4/5 + ws .* ( ...
            5/6 + ws .* ( ...
            6/7 + ws .* ( ...
            7/8 + ws .* (8/9 + ws*(9/10))))))));
    end

    if any(~idx_small)
        wl = w(~idx_small);
        log_term = log1p(-wl) ./ wl;

        f1(~idx_small) = -log_term;
        f2(~idx_small) = ...
            (1 ./ (1-wl) + log_term) ./ wl;
    end

    I1 = (l0 .* V) .* f1;
    I2 = (l0.^2 .* V) .* ...
        (1 ./ Q + (br*V) .* f2);

    dphi = bi .* I1 + gi .* I2;

    phasor = A_act ./ mag_act;
    mag_new = zeros(size(mag_act));

    idx_direct = dl < 500;
    mag_new(idx_direct) = ...
        mag_act(idx_direct) .* exp(dl(idx_direct));

    mag_new(~idx_direct) = ...
        exp(l0(~idx_direct) + dl(~idx_direct));

    A_new(mask) = mag_new .* phasor .* exp(1i .* dphi);

    if any(~isfinite(A_new(:)))
        error('The nonlinear substep produced nonfinite values.');
    end
end

%% =========================================================================
% Four L2 metrics using DCT-I trapezoidal integration weights
%% =========================================================================
function m = compute_four_metrics(A_num, A_ref, A_next, L, M)
    h = L / M;

    w1 = ones(M+1, 1);
    w1([1, end]) = 0.5;
    W = (w1 * w1.') .* h^2;

    ref_L2 = sqrt(sum(W(:) .* abs(A_ref(:)).^2));

    E_direct = A_num - A_ref;
    direct_L2 = sqrt(sum(W(:) .* abs(E_direct(:)).^2));
    direct_Linf = max(abs(E_direct(:)));

    inner_prod = sum(W(:) .* conj(A_ref(:)) .* A_num(:));

    if abs(inner_prod) > 0
        phase_factor = inner_prod / abs(inner_prod);
    else
        phase_factor = 1;
    end

    theta_opt = angle(phase_factor);
    E_phase = A_num - phase_factor .* A_ref;
    phase_L2 = sqrt(sum(W(:) .* abs(E_phase(:)).^2));

    E_amp = abs(A_num) - abs(A_ref);
    amp_L2 = sqrt(sum(W(:) .* E_amp(:).^2));

    if isempty(A_next)
        adj_L2 = NaN;
    else
        E_adj = A_num - A_next;
        adj_L2 = sqrt(sum(W(:) .* abs(E_adj(:)).^2));
    end

    denominator = max(ref_L2, realmin);

    m = struct( ...
        'ref_L2', ref_L2, ...
        'direct_L2', direct_L2, ...
        'direct_rel', direct_L2/denominator, ...
        'direct_Linf', direct_Linf, ...
        'phase_L2', phase_L2, ...
        'phase_rel', phase_L2/denominator, ...
        'phase_shift_rad', theta_opt, ...
        'amp_L2', amp_L2, ...
        'amp_rel', amp_L2/denominator, ...
        'adj_L2', adj_L2, ...
        'adj_rel', adj_L2/denominator);
end

function S = init_metric_struct(n_rows, n_cols)
    tmpl = struct( ...
        'ref_L2', 0, ...
        'direct_L2', 0, ...
        'direct_rel', 0, ...
        'direct_Linf', 0, ...
        'phase_L2', 0, ...
        'phase_rel', 0, ...
        'phase_shift_rad', 0, ...
        'amp_L2', 0, ...
        'amp_rel', 0, ...
        'adj_L2', 0, ...
        'adj_rel', 0);

    S = repmat(tmpl, n_rows, n_cols);
end

function orders = compute_orders_matrix(metrics, step_vec)
    [n_levels, n_snap] = size(metrics);
    tmpl = struct('direct', NaN, 'phase', NaN, 'amp', NaN);
    orders = repmat(tmpl, n_levels, n_snap);

    for s = 1:n_snap
        for k = 2:n_levels
            log_ratio = log(step_vec(k-1)/step_vec(k));

            orders(k, s).direct = safe_order( ...
                metrics(k-1, s).direct_L2, ...
                metrics(k, s).direct_L2, log_ratio);

            orders(k, s).phase = safe_order( ...
                metrics(k-1, s).phase_L2, ...
                metrics(k, s).phase_L2, log_ratio);

            orders(k, s).amp = safe_order( ...
                metrics(k-1, s).amp_L2, ...
                metrics(k, s).amp_L2, log_ratio);
        end
    end
end

function p = safe_order(e1, e2, log_ratio)
    if isfinite(e1) && isfinite(e2) && ...
            e1 > 1e-15 && e2 > 1e-15 && log_ratio > 0
        p = log(e1/e2) / log_ratio;
    else
        p = NaN;
    end
end

function rows = compute_singularity_table( ...
    snaps_tol, tol_list, t_sing, L, M)

    tmpl = struct('tol', NaN, 't', NaN, ...
        'direct_L2', NaN, 'phase_L2', NaN, ...
        'amp_L2', NaN, 'Linf', NaN);

    rows = repmat(tmpl, (numel(tol_list)-1)*numel(t_sing), 1);
    A_ref_all = snaps_tol{1};
    idx = 0;

    for k = 2:numel(tol_list)
        for s = 1:numel(t_sing)
            idx = idx + 1;

            m = compute_four_metrics( ...
                snaps_tol{k}(:, :, s), ...
                A_ref_all(:, :, s), [], L, M);

            rows(idx).tol = tol_list(k);
            rows(idx).t = t_sing(s);
            rows(idx).direct_L2 = m.direct_L2;
            rows(idx).phase_L2 = m.phase_L2;
            rows(idx).amp_L2 = m.amp_L2;
            rows(idx).Linf = m.direct_Linf;
        end
    end
end

%% =========================================================================
% Cache:
% Load only when the initial condition, all parameters, snapshot times,
% threshold, and version are identical.
% Save complete snapshot results, not restart checkpoints.
%% =========================================================================
function A_snaps = run_or_load_snapshots( ...
    cfile, A0, M, L, dt, t_snap, ...
    alpha, beta, gamma, label_str, core_tol)

    if nargin < 11 || isempty(core_tol)
        core_tol = 1e-16;
    end

    meta = struct( ...
        'version', 'radial_spiral_strang_dct1_v2', ...
        'M', M, 'L', L, 'dt', dt, ...
        't_snap', t_snap(:).', ...
        'alpha', alpha, 'beta', beta, 'gamma', gamma, ...
        'core_tol', core_tol);

    if exist(cfile, 'file')
        try
            S = load(cfile, 'A_snaps', 'meta_saved', 'A0_saved');

            valid_cache = ...
                isfield(S, 'A_snaps') && ...
                isfield(S, 'meta_saved') && ...
                isfield(S, 'A0_saved');

            if valid_cache
                valid_cache = ...
                    isequaln(S.meta_saved, meta) && ...
                    isequaln(S.A0_saved, A0) && ...
                    size(S.A_snaps, 1) == M+1 && ...
                    size(S.A_snaps, 2) == M+1 && ...
                    size(S.A_snaps, 3) == numel(t_snap) && ...
                    all(isfinite(S.A_snaps(:)));
            end

            if valid_cache
                fprintf('  -> Loading matching cache: %s\n', cfile);
                A_snaps = S.A_snaps;
                return;
            end

            fprintf('  -> Cache mismatch; recomputing: %s\n', cfile);
        catch ME
            fprintf('  -> Cache read failed; recomputing: %s\n', ME.message);
        end
    end

    A_snaps = solve_log_cgle_strang_snapshots( ...
        A0, M, L, dt, t_snap, ...
        alpha, beta, gamma, label_str, core_tol);

    meta_saved = meta;
    A0_saved = A0;

    save(cfile, 'A_snaps', 'meta_saved', 'A0_saved', '-v7.3');
end

function ensure_dir(d)
    if ~exist(d, 'dir')
        mkdir(d);
    end
end

function tag = safe_tag(tag)
    tag = strrep(tag, '.', 'p');
    tag = strrep(tag, '+', 'pos');
    tag = strrep(tag, '-', 'neg');
end

%% =========================================================================
% Console output
%% =========================================================================
function print_metric_summary_console( ...
    title_str, t_snap, step_list, metrics, orders, M_list)

    fprintf('\n------------------------------------------------------------\n');
    fprintf('  %s summary\n', title_str);
    fprintf('------------------------------------------------------------\n');

    for ts = [10, 100, 300]
        s = find(abs(t_snap-ts) < 1e-9, 1);
        if isempty(s)
            continue;
        end

        fprintf('  t = %.0f\n', t_snap(s));
        fprintf(['    Level         Direct_L2    p_direct ', ...
            ' Phase_L2     Amp_L2       AdjDiff_L2\n']);

        for k = 1:numel(step_list)
            if isempty(M_list)
                label = sprintf('dt=%.5g', step_list(k));
            else
                label = sprintf('%dx%d', M_list(k)+1, M_list(k)+1);
            end

            m = metrics(k, s);
            p = orders(k, s).direct;

            fprintf('    %-13s %.4e   %7.3f   %.4e   %.4e   %.4e\n', ...
                label, m.direct_L2, p, ...
                m.phase_L2, m.amp_L2, m.adj_L2);
        end
    end

    fprintf('------------------------------------------------------------\n\n');
end

%% =========================================================================
% CSV export
%% =========================================================================
function export_time_csv( ...
    filepath, t_snap, M_time, dt_list, dt_all, metrics, orders)

    fid = open_output_file(filepath);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, [ ...
        't,Grid,dt,dt_adj,ref_L2,direct_L2,direct_rel,order_direct,', ...
        'phase_aligned_L2,phase_aligned_rel,order_phase,phase_shift_rad,', ...
        'amplitude_L2,amplitude_rel,order_amp,', ...
        'adjacent_diff_L2,adjacent_diff_rel,direct_Linf\n']);

    for s = 1:numel(t_snap)
        for k = 1:numel(dt_list)
            fprintf(fid, '%.8g,%dx%d,%.10g,%.10g,', ...
                t_snap(s), M_time+1, M_time+1, ...
                dt_list(k), dt_all(k+1));

            write_metric_csv_values(fid, metrics(k, s), orders(k, s));
        end
    end
end

function export_space_csv( ...
    filepath, t_snap, dt_space, M_list, M_all, dx_list, metrics, orders)

    fid = open_output_file(filepath);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, [ ...
        't,Grid,Grid_adj,dx,dt_fixed,ref_L2,direct_L2,direct_rel,', ...
        'order_direct,phase_aligned_L2,phase_aligned_rel,order_phase,', ...
        'phase_shift_rad,amplitude_L2,amplitude_rel,order_amp,', ...
        'adjacent_diff_L2,adjacent_diff_rel,direct_Linf\n']);

    for s = 1:numel(t_snap)
        for k = 1:numel(M_list)
            fprintf(fid, '%.8g,%dx%d,%dx%d,%.10g,%.10g,', ...
                t_snap(s), M_list(k)+1, M_list(k)+1, ...
                M_all(k+1)+1, M_all(k+1)+1, dx_list(k), dt_space);

            write_metric_csv_values(fid, metrics(k, s), orders(k, s));
        end
    end
end

function write_metric_csv_values(fid, m, o)
    values = [ ...
        m.ref_L2, m.direct_L2, m.direct_rel, o.direct, ...
        m.phase_L2, m.phase_rel, o.phase, m.phase_shift_rad, ...
        m.amp_L2, m.amp_rel, o.amp, ...
        m.adj_L2, m.adj_rel, m.direct_Linf];

    fprintf(fid, '%.10e', values(1));
    fprintf(fid, ',%.10e', values(2:end));
    fprintf(fid, '\n');
end

function export_singularity_csv(filepath, rows)
    fid = open_output_file(filepath);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, [ ...
        'core_mask_tol,t,direct_L2_vs_1e_minus300,', ...
        'phase_aligned_L2_vs_1e_minus300,', ...
        'amplitude_L2_vs_1e_minus300,Linf_vs_1e_minus300\n']);

    for k = 1:numel(rows)
        r = rows(k);
        fprintf(fid, '%.0e,%.8g,%.10e,%.10e,%.10e,%.10e\n', ...
            r.tol, r.t, r.direct_L2, ...
            r.phase_L2, r.amp_L2, r.Linf);
    end
end

function fid = open_output_file(filepath)
    fid = fopen(filepath, 'w');
    if fid < 0
        error('Unable to write file: %s', filepath);
    end
end

%% =========================================================================
% Markdown export: list the orders of all three errors without assuming
% a convergence conclusion
%% =========================================================================
function export_reviewer_markdown( ...
    filepath, alpha, beta, gamma, L, a0, xi, core_tol, t_snap, ...
    M_time, dt_list, dt_ref, time_metrics, time_orders, ...
    dt_space, M_list, M_ref, dx_list, ...
    space_metrics, space_orders, sing_rows)

    fid = open_output_file(filepath);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, '# Log-CGLE refinement and mask-sensitivity results\n\n');

    fprintf(fid, '- alpha = %.4g %+.4gi\n', real(alpha), imag(alpha));
    fprintf(fid, '- beta = %.4g %+.4gi\n', real(beta), imag(beta));
    fprintf(fid, '- gamma = %.4g %+.4gi\n', real(gamma), imag(gamma));
    fprintf(fid, '- Domain: [-%.4g, %.4g]^2\n', L/2, L/2);
    fprintf(fid, '- Initial condition: A0 = %.4g*tanh(r/%.4g)*exp(i*theta), A0(0,0)=0.\n', ...
        a0, xi);
    fprintf(fid, '- Baseline core mask: %.0e.\n', core_tol);
    fprintf(fid, '- All tests use the same continuous radial initial condition.\n');
    fprintf(fid, '- L2 norms use tensor-product trapezoidal weights.\n');
    fprintf(fid, '- Orders are computed from errors against a finite-resolution reference.\n');
    fprintf(fid, '- Adjacent differences compare each level with the next listed level.\n');
    fprintf(fid, '- The last temporal adjacent pair is 0.005 versus 0.00125, not a halving.\n');
    fprintf(fid, '- The script does not perform defect detection or infer chaos.\n\n');

    fprintf(fid, '## 1. Spatial refinement\n\n');
    fprintf(fid, 'Fixed dt = %.6g; reference grid = %dx%d.\n\n', ...
        dt_space, M_ref+1, M_ref+1);

    fprintf(fid, [ ...
        '| t | Grid | dx | Direct L2 | p direct | Phase L2 | p phase | ', ...
        'Amplitude L2 | p amplitude | Adjacent L2 | Phase shift |\n']);
    fprintf(fid, '|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n');

    for s = 1:numel(t_snap)
        for k = 1:numel(M_list)
            m = space_metrics(k, s);
            o = space_orders(k, s);

            fprintf(fid, ...
                '| %.0f | %dx%d | %.6g | %.5e | %s | %.5e | %s | %.5e | %s | %.5e | %.5e |\n', ...
                t_snap(s), M_list(k)+1, M_list(k)+1, dx_list(k), ...
                m.direct_L2, order_string(o.direct), ...
                m.phase_L2, order_string(o.phase), ...
                m.amp_L2, order_string(o.amp), ...
                m.adj_L2, m.phase_shift_rad);
        end
    end

    fprintf(fid, '\n## 2. Temporal refinement\n\n');
    fprintf(fid, 'Fixed grid = %dx%d; reference dt = %.6g.\n\n', ...
        M_time+1, M_time+1, dt_ref);

    fprintf(fid, [ ...
        '| t | dt | Direct L2 | p direct | Phase L2 | p phase | ', ...
        'Amplitude L2 | p amplitude | Adjacent L2 | Phase shift |\n']);
    fprintf(fid, '|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n');

    for s = 1:numel(t_snap)
        for k = 1:numel(dt_list)
            m = time_metrics(k, s);
            o = time_orders(k, s);

            fprintf(fid, ...
                '| %.0f | %.6g | %.5e | %s | %.5e | %s | %.5e | %s | %.5e | %.5e |\n', ...
                t_snap(s), dt_list(k), ...
                m.direct_L2, order_string(o.direct), ...
                m.phase_L2, order_string(o.phase), ...
                m.amp_L2, order_string(o.amp), ...
                m.adj_L2, m.phase_shift_rad);
        end
    end

    fprintf(fid, '\n## 3. Core-mask sensitivity\n\n');
    fprintf(fid, 'Reference mask threshold: 1e-300.\n\n');
    fprintf(fid, '| Threshold | t | Direct L2 | Phase L2 | Amplitude L2 | Linf |\n');
    fprintf(fid, '|---:|---:|---:|---:|---:|---:|\n');

    for k = 1:numel(sing_rows)
        r = sing_rows(k);
        fprintf(fid, '| %.0e | %.0f | %.5e | %.5e | %.5e | %.5e |\n', ...
            r.tol, r.t, r.direct_L2, r.phase_L2, r.amp_L2, r.Linf);
    end
end

function str = order_string(p)
    if isfinite(p)
        str = sprintf('%.3f', p);
    else
        str = '---';
    end
end

%% =========================================================================
% Figures 1–2: four errors versus time
%% =========================================================================
function plot_four_metrics_vs_time( ...
    t_snap, metrics, legend_labels, title_str, out_stem)

    fig = figure('Color', 'w', ...
        'Position', [80, 80, 1160, 800], 'Visible', 'off');

    fields = {'direct_L2', 'phase_L2', 'amp_L2', 'adj_L2'};
    panel_titles = { ...
        '(a) Direct complex-field difference', ...
        '(b) Globally phase-aligned difference', ...
        '(c) Amplitude difference', ...
        '(d) Adjacent-resolution difference'};

    markers = {'o-', 's-', '^-', 'd-', 'v-'};
    colors = lines(size(metrics, 1));

    for p = 1:4
        subplot(2, 2, p);
        hold on;

        for k = 1:size(metrics, 1)
            field_name = fields{p};
            y = arrayfun(@(m) m.(field_name), metrics(k, :));

            % Do not display zero values on logarithmic axes; retain them
            % in the CSV files.
            y(~isfinite(y) | y <= 0) = NaN;

            semilogy(t_snap, y, ...
                markers{mod(k-1, numel(markers))+1}, ...
                'Color', colors(k, :), ...
                'LineWidth', 1.6, 'MarkerSize', 6, ...
                'DisplayName', legend_labels{k});
        end

        set(gca, 'YScale', 'log', 'FontSize', 10, 'Box', 'on');
        grid on;
        xlabel('Time t');
        ylabel('L^2 difference');
        title(panel_titles{p}, 'Interpreter', 'none');
        legend('Location', 'best', 'FontSize', 8, ...
            'Interpreter', 'none');
    end

    sgtitle(title_str, 'Interpreter', 'none', ...
        'FontSize', 12, 'FontWeight', 'bold');

    save_pub_figure(fig, out_stem);
    close(fig);
end

%% =========================================================================
% Figure 3: log-log error-resolution plots at representative times
% The second-order reference line is positioned using the t=10 curve and
% serves only as a slope guide.
%% =========================================================================
function plot_loglog_convergence_orders( ...
    t_snap, dt_list, time_metrics, dx_list, space_metrics, out_stem)

    fig = figure('Color', 'w', ...
        'Position', [100, 100, 1120, 460], 'Visible', 'off');

    rep_t = [10, 50, 150, 300];
    markers = {'o-', 's-', '^-', 'd-'};
    colors = lines(numel(rep_t));

    subplot(1, 2, 1);
    hold on;

    for k = 1:numel(rep_t)
        s = find(abs(t_snap-rep_t(k)) < 1e-9, 1);
        if isempty(s)
            continue;
        end

        y = arrayfun(@(m) m.phase_L2, time_metrics(:, s));
        y = y(:).';
        y(~isfinite(y) | y <= 0) = NaN;

        loglog(dt_list, y, markers{k}, ...
            'Color', colors(k, :), ...
            'LineWidth', 1.7, 'MarkerSize', 6, ...
            'DisplayName', sprintf('t = %.0f', rep_t(k)));
    end

    s10 = find(abs(t_snap-10) < 1e-9, 1);
    if ~isempty(s10)
        y_anchor = time_metrics(end, s10).phase_L2;
        if isfinite(y_anchor) && y_anchor > 0
            ref_line = 1.5 .* y_anchor .* ...
                (dt_list ./ dt_list(end)).^2;

            loglog(dt_list, ref_line, 'k--', ...
                'LineWidth', 1.3, ...
                'DisplayName', 'Second-order slope reference');
        end
    end

    set(gca, 'XScale', 'log', 'YScale', 'log', ...
        'FontSize', 10, 'Box', 'on');
    grid on;
    xlabel('\Delta t');
    ylabel('Phase-aligned L^2 difference');
    title('(a) Temporal refinement');
    legend('Location', 'best', 'FontSize', 9);

    subplot(1, 2, 2);
    hold on;

    for k = 1:numel(rep_t)
        s = find(abs(t_snap-rep_t(k)) < 1e-9, 1);
        if isempty(s)
            continue;
        end

        y = arrayfun(@(m) m.phase_L2, space_metrics(:, s));
        y = y(:).';
        y(~isfinite(y) | y <= 0) = NaN;

        loglog(dx_list, y, markers{k}, ...
            'Color', colors(k, :), ...
            'LineWidth', 1.7, 'MarkerSize', 6, ...
            'DisplayName', sprintf('t = %.0f', rep_t(k)));
    end

    set(gca, 'XScale', 'log', 'YScale', 'log', ...
        'FontSize', 10, 'Box', 'on');
    grid on;
    xlabel('\Delta x');
    ylabel('Phase-aligned L^2 difference');
    title('(b) Spatial refinement');
    legend('Location', 'best', 'FontSize', 9);

    save_pub_figure(fig, out_stem);
    close(fig);
end

%% =========================================================================
% Figure 4: amplitude, phase, and inter-grid amplitude differences
%% =========================================================================
function plot_multitime_spiral_comparison( ...
    t_snap, snaps_fine, snaps_ref, M_fine, M_ref, L, out_stem)

    fig = figure('Color', 'w', ...
        'Position', [60, 60, 1320, 840], 'Visible', 'off');

    show_t = [25, 100, 200, 300];
    stride = M_ref / M_fine;

    assert(stride == round(stride), ...
        'The grids must be strictly nested for plotting comparisons.');

    x = linspace(-L/2, L/2, M_fine+1);

    for col = 1:numel(show_t)
        s = find(abs(t_snap-show_t(col)) < 1e-9, 1);
        if isempty(s)
            continue;
        end

        A_fine = snaps_fine(:, :, s);
        A_ref = snaps_ref(1:stride:end, 1:stride:end, s);
        diff_amp = abs(abs(A_fine)-abs(A_ref));

        ax1 = subplot(3, 4, col);
        imagesc(x, x, abs(A_fine).');
        axis xy equal tight;
        colorbar;
        colormap(ax1, parula(256));
        title(sprintf('|A|, %dx%d, t=%.0f', ...
            M_fine+1, M_fine+1, show_t(col)));
        if col == 1
            ylabel('y');
        end

        ax2 = subplot(3, 4, 4+col);
        imagesc(x, x, angle(A_fine).');
        axis xy equal tight;
        colorbar;
        colormap(ax2, hsv(256));
        caxis([-pi, pi]);
        title(sprintf('arg(A), t=%.0f', show_t(col)));
        if col == 1
            ylabel('y');
        end

        ax3 = subplot(3, 4, 8+col);
        imagesc(x, x, diff_amp.');
        axis xy equal tight;
        colorbar;
        colormap(ax3, parula(256));
        title(sprintf('Amplitude difference, t=%.0f', show_t(col)));
        xlabel('x');
        if col == 1
            ylabel('y');
        end
    end

    sgtitle(sprintf( ...
        'Evolution and amplitude differences: %dx%d versus %dx%d', ...
        M_fine+1, M_fine+1, M_ref+1, M_ref+1), ...
        'Interpreter', 'none', 'FontSize', 12, 'FontWeight', 'bold');

    save_pub_figure(fig, out_stem);
    close(fig);
end

%% =========================================================================
% Figure export
%% =========================================================================
function save_pub_figure(fig, out_stem)
    png_file = [out_stem, '.png'];
    pdf_file = [out_stem, '.pdf'];

    if exist('exportgraphics', 'file')
        exportgraphics(fig, png_file, 'Resolution', 300);
        exportgraphics(fig, pdf_file, 'ContentType', 'vector');
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, png_file, '-dpng', '-r300');
        print(fig, pdf_file, '-dpdf');
    end
end