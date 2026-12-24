function [t, Y, info] = solve_gear3(f, J_fun, tspan, y0, h, tol, max_iter, max_norm)
% Zamknięta metoda Geara rzędu 3 (G3, 3-krokowa).
% Punkty startowe y1, y2 wyznaczane są metodą RK4.
% Układ nieliniowy w każdym kroku rozwiązywany jest metodą Newtona z Jakobianem.
% Wzór: y_n = (18*y_{n-1} - 9*y_{n-2} + 2*y_{n-3})/11 + (6*h/11)*f(t_n, y_n)

if nargin < 6 || isempty(tol),      tol = 1e-12;    end
if nargin < 7 || isempty(max_iter), max_iter = 25;  end
if nargin < 8 || isempty(max_norm), max_norm = 1e6; end

y0 = y0(:);
d = length(y0);
I_d = eye(d);
N = floor((tspan(2) - tspan(1)) / h + 1e-12);
t = tspan(1) + (0:N)' * h;
num_pts = N + 1;

Y = NaN(num_pts, d);
Y(1, :) = y0';

info.fevals = 0;
info.jevals = 0;
info.newton_iters = 0;
info.diverged = false;
info.reason = 'ok';
info.stop_idx = num_pts;

if N < 1
    return;
end

% Kroki startowe y1 (oraz y2, jesli N >= 2) za pomoca RK4
n_start = min(2, N);
[~, Y_start, info_rk] = solve_rk4(f, [t(1), t(n_start + 1)], y0, h, max_norm);
info.fevals = info.fevals + info_rk.fevals;

if info_rk.diverged
    info.diverged = true;
    info.reason = 'blad RK4';
    info.stop_idx = info_rk.stop_idx;
    Y(1:info_rk.stop_idx, :) = Y_start(1:info_rk.stop_idx, :);
    return;
end

Y(2:(n_start + 1), :) = Y_start(2:(n_start + 1), :);

if N < 3
    return;
end

alpha = (6 * h) / 11;

% Główna pętla G3 od n = 3
for k = 4:num_pts
    tk = t(k);
    c = (18*Y(k-1, :)' - 9*Y(k-2, :)' + 2*Y(k-3, :)') / 11;

    % Punkt startowy Newtona: poprzedni krok y_{n-1}
    y_curr = Y(k-1, :)';
    converged = false;

    % Sprawdzenie residuum także po ostatniej dozwolonej poprawce.
    for iter = 0:max_iter
        f_val = f(tk, y_curr);
        info.fevals = info.fevals + 1;

        G = y_curr - alpha * f_val - c;

        if norm(G, inf) < tol
            converged = true;
            break;
        end
        if iter == max_iter || any(~isfinite(G))
            break;
        end

        J_f = J_fun(tk, y_curr);
        info.jevals = info.jevals + 1;
        J_G = I_d - alpha * J_f;

        if any(~isfinite(J_G(:))) || rcond(J_G) < 1e-15
            break;
        end

        delta = J_G \ G;
        y_curr = y_curr - delta;
        info.newton_iters = info.newton_iters + 1;

        if any(~isfinite(y_curr))
            break;
        end
    end

    % Próg normy dotyczy rozwiązania kroku, nie iteracji pośrednich.
    if ~converged
        info.diverged = true;
        info.reason = 'brak zb. Newtona';
        info.stop_idx = k - 1;
        break;
    elseif norm(y_curr) > max_norm
        info.diverged = true;
        info.reason = 'rozbieznosc';
        info.stop_idx = k - 1;
        break;
    end

    Y(k, :) = y_curr';
end