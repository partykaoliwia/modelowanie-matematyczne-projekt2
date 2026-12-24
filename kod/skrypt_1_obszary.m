%% SKRYPT 1: Teoretyczne obszary stabilnosci metod AB2 i G3
clear; close all;

phi = linspace(0, 2*pi, 2401);
e_m = @(k) exp(-1i * k * phi);

% Wzor z transformaty Z (a0 = -1):
% h*lambda(phi) = - sum(a_k * e^{-jk*phi}) / sum(b_k * e^{-jk*phi})

% 1. Metoda Adamsa-Bashfortha rzedu 2 (K = 2)
a_ab2 = [-1, 1, 0];
b_ab2 = [0, 3/2, -1/2];
hl_ab2 = - (a_ab2(1) + a_ab2(2)*e_m(1) + a_ab2(3)*e_m(2)) ./ ...
           (b_ab2(1) + b_ab2(2)*e_m(1) + b_ab2(3)*e_m(2));

% 2. Zamknieta metoda Geara rzedu 3 / G3 (K = 3)
a_g3 = [-1, 18/11, -9/11, 2/11];
b_g3 = [6/11, 0, 0, 0];
hl_g3 = - (a_g3(1) + a_g3(2)*e_m(1) + a_g3(3)*e_m(2) + a_g3(4)*e_m(3)) ./ ...
          (b_g3(1) + b_g3(2)*e_m(1) + b_g3(3)*e_m(2) + b_g3(4)*e_m(3));

% Test po obu stronach granicy przed wypelnieniem obszarow.
assert(czy_stabilny(-0.5, 'AB2') && ~czy_stabilny(-2, 'AB2'));
assert(czy_stabilny(-5, 'G3') && ~czy_stabilny(1, 'G3'));

%% Rysowanie obszarow stabilnosci
figure('Name', 'Obszary stabilnosci AB2 i G3', 'Position', [100, 100, 1150, 480]);

% --- Panel 1: AB2 ---
subplot(1, 2, 1); hold on; grid on; axis equal;
niebieski = [0.72 0.88 1.0];
fill(real(hl_ab2), imag(hl_ab2), niebieski, 'EdgeColor', 'b', 'LineWidth', 2);
xline(0, 'k--', 'LineWidth', 0.8);
yline(0, 'k--', 'LineWidth', 0.8);

xlim([-1.4, 0.4]); ylim([-1.1, 1.1]);
xlabel('Re(h\lambda)'); ylabel('Im(h\lambda)');
title('AB2: obszar stabilności wewnątrz pętli');

% --- Panel 2: G3 ---
subplot(1, 2, 2); hold on; grid on; axis equal;
set(gca, 'Color', niebieski);
fill(real(hl_g3), imag(hl_g3), 'w', 'EdgeColor', 'r', 'LineWidth', 2);
xline(0, 'k--', 'LineWidth', 0.8);
yline(0, 'k--', 'LineWidth', 0.8);

xlim([-3.0, 8.0]); ylim([-4.5, 4.5]);
xlabel('Re(h\lambda)'); ylabel('Im(h\lambda)');
title('G3: obszar stabilności na zewnątrz pętli');

% Informacje liczbowe do sprawozdania
fprintf('AB2   - przedzial stabilnosci na osi rzeczywistej: (-1, 0)\n');
fprintf('G3 - minimalna czesc rzeczywista granicy:         %.4f\n', min(real(hl_g3)));
fprintf('G3 - przeciecie petli niestabilnej z Re>0:        %.4f\n', max(real(hl_g3)));
