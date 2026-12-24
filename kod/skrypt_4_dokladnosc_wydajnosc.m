%% SKRYPT 4: Badanie dokladnosci (rzad zbieznosci) i wydajnosci
clear; close all;
addpath('modele', 'solvery');

opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);

uklady(1).nazwa = 'Układ (a)';
uklady(1).f     = @f_uklad_a;
uklady(1).J     = @J_uklad_a;
uklady(1).T     = 20;

uklady(2).nazwa = 'Układ (b)';
uklady(2).f     = @f_uklad_b;
uklady(2).J     = @J_uklad_b;
uklady(2).T     = 20;

% Liczby krokow N -> h = T / N (dokladny podzial przedzialu [0, T])
N_list = [200, 400, 800, 1600, 3200, 6400, 12800];
n_tests = length(N_list);

for u = 1:2
    uk = uklady(u);
    [~, y0] = uk.f(0, zeros(3, 1));
    tspan = [0, uk.T];

    h_vec      = zeros(n_tests, 1);
    err_ab2    = zeros(n_tests, 1);
    err_g3     = zeros(n_tests, 1);
    feval_ab2  = zeros(n_tests, 1);
    feval_g3   = zeros(n_tests, 1);
    time_ab2   = zeros(n_tests, 1);
    time_g3    = zeros(n_tests, 1);

    for k = 1:n_tests
        N = N_list(k);
        h = uk.T / N;
        h_vec(k) = h;

        % Rozwiazanie referencyjne dokladnie w wezlach metody
        t_nodes = (0:N)' * h;
        [~, Y_ref] = ode45(uk.f, t_nodes, y0, opts);

        % --- AB2 (pomiar czasu jako mediana z 3 przebiegow dla mniejszego szumu) ---
        t_runs = zeros(3, 1);
        for r = 1:3
            tic;
            [~, Y_ab, inf_ab] = solve_ab2(uk.f, tspan, y0, h);
            t_runs(r) = toc;
        end
        time_ab2(k)  = median(t_runs);
        feval_ab2(k) = inf_ab.fevals;

        % --- G3 ---
        for r = 1:3
            tic;
            [~, Y_g3, inf_g3] = solve_gear3(uk.f, uk.J, tspan, y0, h);
            t_runs(r) = toc;
        end
        time_g3(k)  = median(t_runs);
        feval_g3(k) = inf_g3.fevals;
        if inf_ab.diverged || inf_g3.diverged
            error('%s, h=%g: AB2 - %s, G3 - %s', ...
                uk.nazwa, h, inf_ab.reason, inf_g3.reason);
        end
        err_ab2(k) = max(vecnorm(Y_ab - Y_ref, 2, 2));
        err_g3(k)   = max(vecnorm(Y_g3 - Y_ref, 2, 2));
    end

    % Empiryczny rzad zbieznosci p z regresji log(E) = p*log(h) + c
    % (bierzemy 5 najmniejszych krokow, czyli obszar asymptotyczny)
    idx_fit = (n_tests - 4):n_tests;
    p_ab2 = polyfit(log(h_vec(idx_fit)), log(err_ab2(idx_fit)), 1);
    p_g3  = polyfit(log(h_vec(idx_fit)), log(err_g3(idx_fit)), 1);

    % --- Tabela w konsoli ---
    fprintf('\n================ %s (T = %.0f) ================\n', uk.nazwa, uk.T);
    fprintf('%10s | %11s | %11s | %8s | %8s | %9s | %9s\n', ...
        'h', 'E_AB2', 'E_G3', 'fev_AB2', 'fev_G3', 't_AB2[ms]', 't_G3[ms]');
    fprintf('%s\n', repmat('-', 1, 82));
    for k = 1:n_tests
        fprintf('%10.6f | %11.3e | %11.3e | %8d | %8d | %9.2f | %9.2f\n', ...
            h_vec(k), err_ab2(k), err_g3(k), feval_ab2(k), feval_g3(k), ...
            1e3*time_ab2(k), 1e3*time_g3(k));
    end
    fprintf('Wyznaczony rzad zbieznosci AB2:   p = %.4f (teoria: 2)\n', p_ab2(1));
    fprintf('Wyznaczony rzad zbieznosci G3: p = %.4f (teoria: 3)\n', p_g3(1));

    % --- Wykresy: Rzad zbieznosci + Wydajnosc ---
    figure('Name', [uk.nazwa ' - Dokladnosc i wydajnosc'], 'Position', [90, 120, 1250, 420]);

    % Panel 1: Błąd globalny E(h) vs h (log-log)
    subplot(1, 3, 1);
    loglog(h_vec, err_ab2, 'bo-', 'LineWidth', 1.6, 'MarkerSize', 6); hold on; grid on;
    loglog(h_vec, err_g3,  'rs-', 'LineWidth', 1.6, 'MarkerSize', 6);

    % Linie odniesienia O(h^2) i O(h^3)
    ref_h2 = err_ab2(end) * (h_vec / h_vec(end)).^2 * 1.8;
    ref_h3 = err_g3(end)  * (h_vec / h_vec(end)).^3 * 0.5;
    loglog(h_vec, ref_h2, 'b--', 'LineWidth', 1.0);
    loglog(h_vec, ref_h3, 'r--', 'LineWidth', 1.0);

    xlabel('krok h'); ylabel('Błąd globalny E(h)');
    title(sprintf('%s: p_{AB2} = %.2f, p_{G3} = %.2f', ...
        uk.nazwa, p_ab2(1), p_g3(1)));
    legend({'AB2', 'G3', 'O(h^2)', 'O(h^3)'}, 'Location', 'southeast');

    % Panel 2: Dokladnosc vs liczba wywolan funkcji f (diagram pracy)
    subplot(1, 3, 2);
    loglog(feval_ab2, err_ab2, 'bo-', 'LineWidth', 1.6, 'MarkerSize', 6); hold on; grid on;
    loglog(feval_g3,  err_g3,  'rs-', 'LineWidth', 1.6, 'MarkerSize', 6);
    xlabel('Liczba wywołań {\bf f}'); ylabel('Błąd globalny E(h)');
    title('Błąd a liczba wywołań');
    legend({'AB2', 'G3'}, 'Location', 'southwest');

    % Panel 3: Dokladnosc vs czas obliczen
    subplot(1, 3, 3);
    loglog(1e3*time_ab2, err_ab2, 'bo-', 'LineWidth', 1.6, 'MarkerSize', 6); hold on; grid on;
    loglog(1e3*time_g3,  err_g3,  'rs-', 'LineWidth', 1.6, 'MarkerSize', 6);
    xlabel('Czas obliczeń [ms]'); ylabel('Błąd globalny E(h)');
    title('Błąd a czas obliczeń');
    legend({'AB2', 'G3'}, 'Location', 'southwest');
end