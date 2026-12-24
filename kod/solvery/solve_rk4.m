function [t, Y, info] = solve_rk4(f, tspan, y0, h, max_norm)
% Klasyczna metoda Rungego-Kutty rzędu 4 (jednokrokowa).
% Używana do wyznaczania kroków startowych dla AB2 i G3.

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

fevals = 0;
diverged = false;
stop_idx = num_pts;

for k = 1:N
    tk = t(k);
    yk = Y(k, :)';

    k1 = f(tk, yk);
    k2 = f(tk + h/2, yk + (h/2)*k1);
    k3 = f(tk + h/2, yk + (h/2)*k2);
    k4 = f(tk + h, yk + h*k3);
    fevals = fevals + 4;

    y_next = yk + (h/6) * (k1 + 2*k2 + 2*k3 + k4);

    if any(~isfinite(y_next)) || norm(y_next) > max_norm
        diverged = true;
        stop_idx = k;
        break;
    end

    Y(k+1, :) = y_next';
end

info.fevals = fevals;
info.diverged = diverged;
info.stop_idx = stop_idx;