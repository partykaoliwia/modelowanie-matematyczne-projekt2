function J = J_uklad_b(~, Y)
% Analityczna macierz Jakobiego 3x3 dla ukladu (b).
% Y = [x; y; z]

x = Y(1);
y = Y(2);
z = Y(3);

J = [ 1 - (1/4)*y, -(1/4)*x, 0;
    (1/10)*y, -1 + (1/10)*x - (3/10)*z, -(3/10)*y;
    0, (1/4)*z, -1 + (1/4)*y ];