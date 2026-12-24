function J = J_uklad_a(~, Y)
% Analityczna macierz Jakobiego 3x3 dla ukladu (a).
% Y = [x; y; z]

x = Y(1);
y = Y(2);
z = Y(3);

J = [ -1/10 - (3/5)*y + (1/5)*z, -(3/5)*x, (1/5)*x;
    (3/10)*y, -1/10 + (3/10)*x - (2/5)*z, -(2/5)*y;
    -(1/10)*z, (4/5)*z, -2 - (1/10)*x + (4/5)*y ];