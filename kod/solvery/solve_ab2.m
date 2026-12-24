function [t, Y, info] = solve_ab2(f, tspan, y0, h, max_norm)
% Jawna metoda Adamsa-Bashfortha rzędu 2 (AB2, 2-krokowa).
% Punkt startowy y1 wyznaczany jest metodą RK4.
% Wzór: y_n = y_{n-1} + (h/2) * [3*f(t_{n-1}, y_{n-1}) - f(t_{n-2}, y_{n-2})]

if nargin < 5 || isempty(max_norm)
    max_norm = 1e6;
end

y0 = y0(:);
d = length(y0);
N = floor((tspan(2) - tspan(1)) / h + 1e-12);
t = tspan(1) + (0:N)' * h;
num_pts = N + 1;

Y = NaN(num_pts, d);
Y(1, :) = y0';

info.fevals = 0;
info.diverged = false;
info.reason = 'ok';
info.stop_idx = num_pts;

if N < 1
    return;
end

% Krok startowy y1 za pomocą RK4
[~, Y_start, info_rk] = solve_rk4(f, [t(1), t(2)], y0, h, max_norm);
info.fevals = info.fevals + info_rk.fevals;

if info_rk.diverged
    info.diverged = true;
    info.reason = 'blad RK4';
    info.stop_idx = 1;
    return;
end

Y(2, :) = Y_start(2, :);

if N < 2
    return;
end

% Wartości prawej strony dla dwóch pierwszych punktów
f_prev2 = f(t(1), Y(1, :)');
f_prev1 = f(t(2), Y(2, :)');
info.fevals = info.fevals + 2;

% Główna pętla AB2 od n = 2
for k = 3:num_pts
    y_new = Y(k-1, :)' + (h/2) * (3*f_prev1 - f_prev2);

    if any(~isfinite(y_new)) || norm(y_new) > max_norm
        info.diverged = true;
        info.reason = 'rozbieznosc';
        info.stop_idx = k - 1;
        break;
    end

    Y(k, :) = y_new';

    if k < num_pts
        f_prev2 = f_prev1;
        f_prev1 = f(t(k), y_new);
        info.fevals = info.fevals + 1;
    end
end