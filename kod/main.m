clear; clc;
if ~exist('wykresy', 'dir')
    mkdir('wykresy');
end

skrypt_1_obszary
zapisz_wykresy('1_obszary');

skrypt_2_stabilnosc_teoria
zapisz_wykresy('2_teoria');

skrypt_3_stabilnosc_eksperyment
zapisz_wykresy('3_eksperyment');

skrypt_4_dokladnosc_wydajnosc
zapisz_wykresy('4_dokladnosc');

close all;
disp('Gotowe!');

function zapisz_wykresy(prefiks)
    figs = findobj('Type', 'figure');
    for k = 1:length(figs)
        osie = findobj(figs(k), 'Type', 'axes');
        for j = 1:length(osie)
            osie(j).FontSize = 14;
            osie(j).Toolbar.Visible = 'off';
        end
        set(findobj(figs(k), 'Type', 'legend'), 'FontSize', 13);
        nazwa = sprintf('wykresy/%s_%d', prefiks, figs(k).Number);
        exportgraphics(figs(k), [nazwa '.pdf'], 'ContentType', 'vector');
        %exportgraphics(figs(k), [nazwa '.png'], 'Resolution', 300);
    end
end
