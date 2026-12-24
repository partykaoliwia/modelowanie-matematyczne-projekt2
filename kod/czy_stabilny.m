function stab = czy_stabilny(h_lambda, metoda)
% Sprawdza, czy punkty h_lambda należą do obszaru stabilności
% metody 'AB2' lub 'G3' (wszystkie pierwiastki |z| < 1).

stab = false(size(h_lambda));
metoda = upper(strtrim(metoda));

for idx = 1:numel(h_lambda)
    mu = h_lambda(idx);
    switch metoda
        case 'AB2'
            % z^2 - (1 + 3/2*mu)*z + 1/2*mu = 0
            p = [1, -(1 + 1.5*mu), 0.5*mu];
        case {'G3'}
            % (11 - 6*mu)*z^3 - 18*z^2 + 9*z - 2 = 0
            if abs(11 - 6*mu) < 1e-14
                stab(idx) = false;
                continue;
            end
            p = [11 - 6*mu, -18, 9, -2];
        otherwise
            error('Nieznana metoda: %s. Uzyj ''AB2'' lub ''G3''.', metoda);
    end

    r = roots(p);
    % Margines na błędy roots dla punktów na granicy.
    stab(idx) = all(abs(r) < 1 - 1e-12);
end