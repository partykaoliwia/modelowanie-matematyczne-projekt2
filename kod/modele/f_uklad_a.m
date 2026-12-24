function [dy, y0] = f_uklad_a(~, Y)
% Prawa strona układu równań (a).
% Y = [x; y; z]

x = Y(1);
y = Y(2);
z = Y(3);

dx = 2   - (1/10)*x - (3/5)*x*y  + (1/5)*x*z;
dy_ = 3/2 - (1/10)*y + (3/10)*x*y - (2/5)*y*z;
dz = 1   - 2*z      - (1/10)*x*z + (4/5)*y*z;

dy = [dx; dy_; dz];

if nargout > 1
    y0 = [3; 2; 1];
end