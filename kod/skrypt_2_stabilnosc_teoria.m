%% SKRYPT 2: Teoretyczna analiza stabilnosci (linearyzacja i wartosci wlasne)
clear; close all;
addpath('modele', 'solvery');

opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);

% Konfiguracja dla obu ukladow
uklady(1).nazwa  = 'Układ (a)';
uklady(1).f      = @f_uklad_a;
uklady(1).J      = @J_uklad_a;
uklady(1).tspan  = [0, 25];
uklady(1).h_demo = 0.43;      % krotkie naruszenie warunku AB2
uklady(1).x_max  = 5;

uklady(2).nazwa  = 'Układ (b)';
uklady(2).f      = @f_uklad_b;
uklady(2).J      = @J_uklad_b;
uklady(2).tspan  = [0, 40];
uklady(2).h_demo = 0.25;      % przykladowy krok do podswietlenia przedzialow
uklady(2).x_max  = 40;

% Siatka krokow h do mapy stabilnosci 2D (czas vs krok h)
h_grid = linspace(0.01, 1.5, 120);

for u = 1:2
    uk = uklady(u);
    [~, y0] = uk.f(0, zeros(3, 1));
    t_ref = linspace(uk.tspan(1), uk.tspan(2), 1001)';
    [~, Y_ref] = ode45(uk.f, t_ref, y0, opts);

    nt = length(t_ref);
    L = zeros(nt, 3);               % wartosci wlasne lambda_i(t)
    h_kryt_ab2 = zeros(nt, 1);      % chwilowy krok krytyczny dla AB2

    for k = 1:nt
        lam = eig(uk.J(t_ref(k), Y_ref(k, :)'));
        % Sortowanie po czesci rzeczywistej (malejaco) dla czytelnosci
        [~, ord] = sort(real(lam), 'descend');
        lam = lam(ord);
        L(k, :) = lam.';

        % Chwilowy krok krytyczny dla AB2 (bisekcja)
        % AB2 ma obszar stabilnosci wylacznie w Re(h*lambda) <= 0
        if any(real(lam) >= 0)
            h_kryt_ab2(k) = 0;
        else
            h_lo = 0;
            h_hi = 1.1 / max(abs(lam));   % gwarantowane wyjscie poza obszar AB2
            for it = 1:28
                h_mid = 0.5 * (h_lo + h_hi);
                if all(czy_stabilny(h_mid * lam, 'AB2'))
                    h_lo = h_mid;
                else
                    h_hi = h_mid;
                end
            end
            h_kryt_ab2(k) = h_lo;
        end
    end

    % Mapy 2D: czy koniunkcja (wszystkie 3 h*lambda_i w obszarze) jest spelniona
    nh = length(h_grid);
    mapa_ab2 = false(nh, nt);
    mapa_g3  = false(nh, nt);

    for ih = 1:nh
        h_val = h_grid(ih);
        % Dla AB2 znamy juz granice z bisekcji. Dla Geara sprawdzamy kazde h.
        mapa_ab2(ih, :) = h_val < h_kryt_ab2';
        mapa_g3(ih, :)  = all(czy_stabilny(h_val * L, 'G3'), 2)';
    end

    % --- Podsumowanie w konsoli ---
    fprintf('\n%s - lokalne kryterium z linearyzacji\n', uk.nazwa);
    fprintf('Zakres Re(lambda): [%.4f, %.4f]\n', min(real(L(:))), max(real(L(:))));
    fprintf('Zakres Im(lambda): [%.4f, %.4f]\n', min(imag(L(:))), max(imag(L(:))));
    proc_re_neg = 100 * mean(all(real(L) < 0, 2));
    fprintf('Probki ze wszystkimi Re(lambda) < 0: %.1f%%\n', proc_re_neg);
    if min(h_kryt_ab2) > 0
        fprintf('AB2: minimum h_kryt = %.5f, na koncu = %.5f\n', ...
            min(h_kryt_ab2), h_kryt_ab2(end));
    else
        fprintf('AB2: brak dodatniego kroku spelniajacego warunek przez caly czas.\n');
    end
    if any(h_kryt_ab2 > 0)
        fprintf('Zakres chwilowego h_kryt AB2 (>0): [%.5f, %.5f]\n', ...
            min(h_kryt_ab2(h_kryt_ab2 > 0)), max(h_kryt_ab2));
    end

    globalne_g3 = all(mapa_g3, 2);
    fprintf('G3, siatka h od %.2f do %.2f: ', h_grid(1), h_grid(end));
    if all(globalne_g3)
        fprintf('wszystkie badane kroki spelniaja warunek we wszystkich chwilach siatki.\n');
    elseif ~any(globalne_g3)
        fprintf('zaden badany krok nie spelnia warunku we wszystkich chwilach siatki.\n');
    else
        fprintf('kroki spelniajace warunek we wszystkich chwilach siatki:\n');
        disp(h_grid(globalne_g3));
    end

    stab_demo_ab2 = all(czy_stabilny(uk.h_demo * L, 'AB2'), 2);
    stab_demo_g3 = all(czy_stabilny(uk.h_demo * L, 'G3'), 2);
    fprintf('h = %.2f, odsetek probek spelniajacych warunek: AB2 %.1f%%, G3 %.1f%%\n', ...
        uk.h_demo, 100*mean(stab_demo_ab2), 100*mean(stab_demo_g3));

    % --- Wykres A: Wartosci wlasne i krok krytyczny AB2 ---
    figure('Name', [uk.nazwa ' - Wartosci wlasne i h_kryt'], 'Position', [80, 80, 1200, 420]);

    subplot(1, 3, 1); hold on; grid on;
    plot(t_ref, real(L), 'LineWidth', 1.4);
    yline(0, 'k--', 'LineWidth', 1);
    xlabel('t'); ylabel('Re(\lambda_i(t))');
    title([uk.nazwa ': części rzeczywiste \lambda_i(t)']);
    legend('\lambda_1', '\lambda_2', '\lambda_3', 'Location', 'best');

    subplot(1, 3, 2); hold on; grid on;
    plot(real(L), imag(L), '.', 'MarkerSize', 6);
    xline(0, 'k--', 'LineWidth', 1);
    yline(0, 'k--', 'LineWidth', 1);
    xlabel('Re(\lambda)'); ylabel('Im(\lambda)');
    title([uk.nazwa ': widmo jakobianu']);

    subplot(1, 3, 3); hold on; grid on;
    plot(t_ref, h_kryt_ab2, 'b-', 'LineWidth', 1.6);
    xlabel('t'); ylabel('h_{kryt}(t)');
    title([uk.nazwa ': krok krytyczny AB2']);
    ylim([0, max(0.1, 1.15 * max(h_kryt_ab2))]);

    % --- Wykres B: Mapy stabilnosci (t, h) oraz przedzialy stabilnosci na rozwiazaniu ---
    figure('Name', [uk.nazwa ' - Mapy stabilnosci w czasie'], 'Position', [120, 120, 1200, 680]);

    % Mapa 2D dla AB2
    subplot(2, 2, 1);
    rysuj_mape(t_ref, h_grid, mapa_ab2);
    plot(t_ref, h_kryt_ab2, 'k-', 'LineWidth', 1.5);
    yline(uk.h_demo, 'b--', 'LineWidth', 1.2);
    xlabel('t'); ylabel('krok h');
    title([uk.nazwa ' – mapa AB2']);

    % Mapa 2D dla G3
    subplot(2, 2, 2);
    rysuj_mape(t_ref, h_grid, mapa_g3);
    yline(uk.h_demo, 'b--', 'LineWidth', 1.2);
    xlabel('t'); ylabel('krok h');
    title([uk.nazwa ' – mapa G3']);

    % Rozwiazanie z podswietlonymi przedzialami stabilnosci dla h_demo (AB2)
    subplot(2, 2, 3); hold on; grid on;
    rysuj_tlo_stabilnosci(t_ref, Y_ref, stab_demo_ab2, uk.x_max);
    plot(t_ref, Y_ref, 'LineWidth', 1.5);
    xlabel('t'); ylabel('x(t), y(t), z(t)');
    title(sprintf('AB2, h = %.2f', uk.h_demo));
    legend({'x(t)', 'y(t)', 'z(t)'}, 'Location', 'eastoutside');

    % Rozwiazanie z podswietlonymi przedzialami stabilnosci dla h_demo (G3)
    subplot(2, 2, 4); hold on; grid on;
    rysuj_tlo_stabilnosci(t_ref, Y_ref, stab_demo_g3, uk.x_max);
    plot(t_ref, Y_ref, 'LineWidth', 1.5);
    xlabel('t'); ylabel('x(t), y(t), z(t)');
    title(sprintf('G3, h = %.2f', uk.h_demo));
    legend({'x(t)', 'y(t)', 'z(t)'}, 'Location', 'eastoutside');
end

%% Kolorowe prostokaty, aby zachowac wektorowy PDF
function rysuj_mape(t, h, mapa)
hold on;
set(gca, 'Color', [0.95 0.72 0.72]);
granice = [h(1), (h(1:end-1) + h(2:end))/2, h(end)];
pierwszy = 1;
for k = 1:length(h)
    % Polacz sasiednie wiersze z tymi samymi przedzialami czasu.
    if k == length(h) || ~isequal(mapa(k,:), mapa(k+1,:))
        zielone_pasy(t, mapa(k,:), granice(pierwszy), granice(k+1));
        pierwszy = k + 1;
    end
end
axis([t(1), t(end), h(1), h(end)]);
box on;
end

function rysuj_tlo_stabilnosci(t, Y, maska, x_max)
ymin = min(Y(:)) - 0.1 * (max(Y(:)) - min(Y(:)));
ymax = max(Y(:)) + 0.1 * (max(Y(:)) - min(Y(:)));
set(gca, 'Color', [0.98 0.86 0.86]);
zielone_pasy(t, maska, ymin, ymax);
ylim([ymin, ymax]);
xlim([t(1), x_max]);
end

function zielone_pasy(t, maska, ymin, ymax)
granice = [t(1); (t(1:end-1) + t(2:end))/2; t(end)];
d = diff([false; maska(:); false]);
starts = find(d == 1);
ends   = find(d == -1);
for i = 1:length(starts)
    t1 = granice(starts(i));
    t2 = granice(ends(i));
    patch([t1 t2 t2 t1], [ymin ymin ymax ymax], ...
        [0.82 0.95 0.84], 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
end