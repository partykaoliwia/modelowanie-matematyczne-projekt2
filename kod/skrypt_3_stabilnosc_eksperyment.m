%% SKRYPT 3: Eksperymentalna weryfikacja stabilnosci
clear; close all;
addpath('modele', 'solvery');

opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
max_norm = 1e3;
h_min_a = 0.4265;   % minimum z linearyzacji AB2 w skrypcie 2

uklady(1).nazwa   = 'Układ (a)';
uklady(1).f       = @f_uklad_a;
uklady(1).J       = @J_uklad_a;
uklady(1).tspan   = [0, 25];
uklady(1).h_ab2   = [0.05, 0.42, 0.43, 0.48, 0.60];
uklady(1).h_gear3 = [0.05, 0.25, 0.48, 0.80, 1.20];
uklady(1).h_scan  = (5:150)/100;

uklady(2).nazwa   = 'Układ (b)';
uklady(2).f       = @f_uklad_b;
uklady(2).J       = @J_uklad_b;
uklady(2).tspan   = [0, 40];
uklady(2).h_ab2   = [0.02, 0.15, 0.30, 0.50, 0.55];
uklady(2).h_gear3 = [0.02, 0.15, 0.40, 0.52, 1.00];
uklady(2).h_scan  = (2:150)/100;

for u = 1:2
    uk = uklady(u);
    [~, y0] = uk.f(0, zeros(3, 1));
    sol_ref = ode45(uk.f, uk.tspan, y0, opts);
    t_ref = linspace(0, uk.tspan(2), 2001)';
    Y_ref = deval(sol_ref, t_ref)';

    fprintf('\n%s - eksperyment, T = %g, prog normy = %g\n', ...
        uk.nazwa, uk.tspan(2), max_norm);

    % Porownanie trajektorii dla wybranych krokow
    for m = 1:2
        if m == 1
            metoda = 'AB2';
            kroki = uk.h_ab2;
        else
            metoda = 'G3';
            kroki = uk.h_gear3;
        end

        fig = figure('Name', [uk.nazwa ' - ' metoda], 'Position', [60, 100, 1300, 610]);
        if m == 1
            fig_ab2 = fig;
        end
        sgtitle([uk.nazwa ' - ' metoda '   |   x – czerwony, y – niebieski, z – zielony, ode45 – czarny']);

        for i = 1:length(kroki)
            h = kroki(i);
            if m == 1
                [t, Y, info] = solve_ab2(uk.f, uk.tspan, y0, h, max_norm);
            else
                [t, Y, info] = solve_gear3(uk.f, uk.J, uk.tspan, y0, h, 1e-12, 25, max_norm);
            end

            subplot(2, 3, i);
            rysuj_przebieg(t_ref, Y_ref, t, Y, info, h);

            % W ukladzie (b) pochodna x*z jest zerowa, wiec x*z = 8*2.
            if u == 2 && ~info.diverged
                blad_xz = max(abs(Y(:,1).*Y(:,3) - 16));
                fprintf('%-6s h=%.2f: max |x*z - 16| = %.4g\n', metoda, h, blad_xz);
            end
        end
    end

    % Skan kontynuujemy po przerwaniu, bo wiekszy krok moze sie udac.
    max_err_ab2 = NaN(size(uk.h_scan));
    max_err_g3 = NaN(size(uk.h_scan));
    przerwano_ab2 = false;
    przerwano_g3 = false;

    for k = 1:length(uk.h_scan)
        h = uk.h_scan(k);
        [t, Y, info] = solve_ab2(uk.f, uk.tspan, y0, h, max_norm);
        if info.diverged
            if ~przerwano_ab2
                fprintf('AB2: pierwsze przerwanie w skanie przy h=%.2f (%s)\n', h, info.reason);
                przerwano_ab2 = true;
            end
        else
            blad = vecnorm(Y - deval(sol_ref, t)', 2, 2);
            max_err_ab2(k) = max(blad);
            if u == 1 && (h == 0.44 || h == 0.45)
                fprintf('AB2 h=%.2f: E_max=%.4g, E(t=%.2f)=%.4g\n', h, max(blad), t(end), blad(end));
            end
            if u == 2 && (h == 0.52 || h == 0.53)
                fprintf('AB2 h=%.2f: ukonczono, E_max=%.4g\n', h, max(blad));
            end
        end

        [t, Y, info] = solve_gear3(uk.f, uk.J, uk.tspan, y0, h, 1e-12, 25, max_norm);
        if info.diverged
            if ~przerwano_g3
                fprintf('G3: pierwsze przerwanie w skanie przy h=%.2f (%s)\n', h, info.reason);
                przerwano_g3 = true;
            end
        else
            blad = vecnorm(Y - deval(sol_ref, t)', 2, 2);
            max_err_g3(k) = max(blad);
            if u == 1 && (h == 1.20 || h == 1.50)
                fprintf('G3 h=%.2f: bledy startu RK4 %.4g, %.4g, E_max=%.4g\n', ...
                    h, blad(2), blad(3), max(blad));
            end
        end
    end
    if ~przerwano_ab2
        fprintf('AB2: brak przerwan w skanie do h=%.2f\n', uk.h_scan(end));
    end
    if ~przerwano_g3
        fprintf('G3: brak przerwan w skanie do h=%.2f\n', uk.h_scan(end));
    end

    % Przerwane przebiegi pozostaja NaN i tworza przerwy na wykresie.
    figure(fig_ab2);
    subplot(2, 3, 6);
    semilogy(uk.h_scan, max_err_ab2, 'b.-', 'LineWidth', 1.2);
    hold on; grid on;
    semilogy(uk.h_scan, max_err_g3, 'r.-', 'LineWidth', 1.2);
    if u == 1
        xline(h_min_a, 'k--', sprintf('h_{min} = %.4f', h_min_a), ...
            'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
    end
    xlabel('krok h'); ylabel('Błąd globalny E(h)');
    title('Błąd ukończonych przebiegów');
    legend('AB2', 'G3', 'Location', 'southeast');
end

function rysuj_przebieg(t_ref, Y_ref, t, Y, info, h)
plot(t_ref, Y_ref(:,1), 'k-', t_ref, Y_ref(:,2), 'k--', ...
    t_ref, Y_ref(:,3), 'k:', 'LineWidth', 1.2);
hold on; grid on;
idx = 1:info.stop_idx;
plot(t(idx), Y(idx,1), 'r-', t(idx), Y(idx,2), 'b-', ...
    t(idx), Y(idx,3), 'g-', 'LineWidth', 1.3);

dol = min(Y_ref(:));
gora = max(Y_ref(:));
zakres = gora - dol;
if info.diverged
    % Szersza skala pokazuje przebieg przed przerwaniem i zachowuje czytelność referencji.
    ylim([dol - zakres, gora + zakres]);
    t_stop = t(info.stop_idx + 1);
    xline(t_stop, 'k--', 'HandleVisibility', 'off');
    opis = strrep(info.reason, 'rozbieznosc', 'rozbieżność');
    opis = strrep(opis, 'blad RK4', 'błąd RK4');
    title(sprintf('h = %.2f, %s (t = %.2f)', h, opis, t_stop), 'FontSize', 12);
else
    ylim([min(dol, min(Y(:))) - 0.1*zakres, max(gora, max(Y(:))) + 0.1*zakres]);
    title(sprintf('h = %.2f', h));
end
xlim([t_ref(1), t_ref(end)]);
xlabel('t'); ylabel('x, y, z');
end
