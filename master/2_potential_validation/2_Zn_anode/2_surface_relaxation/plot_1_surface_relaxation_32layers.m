%% Zn(0001) Surface Relaxation - 32-Layer HDNNP Model
% Calculates interlayer spacing and surface relaxation
% relative to the optimized bulk structure.

clear; clc; close all;

atomsPerLayer = 25;
expectedLayers = 32;

%% ===== File paths =====
bulk_file = ...
    "Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/4_interlayer_spacing_optim/1_bulk_32/finaldata";

surface_file = ...
    "Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/4_interlayer_spacing_optim/2_surface_32/finaldata";


%% ===== Read atomic z coordinates =====
z_bulk    = read_z_lammps_data(bulk_file);
z_surface = read_z_lammps_data(surface_file);

% Validate number of atoms
assert(numel(z_bulk) == expectedLayers * atomsPerLayer, ...
    'Unexpected number of atoms in bulk structure.');

assert(numel(z_surface) == expectedLayers * atomsPerLayer, ...
    'Unexpected number of atoms in surface structure.');


%% ===== Calculate interlayer spacing =====
d_bulk    = get_spacing(z_bulk, atomsPerLayer);
d_surface = get_spacing(z_surface, atomsPerLayer);


%% ===== Bulk reference =====
% Central region of the optimized bulk structure
n = numel(d_bulk);
refRange = ceil(n*0.25):floor(n*0.75);

d_bulk_ref = mean(d_bulk(refRange));


%% ===== Surface relaxation (%) =====
% Delta d(i,i+1) = (d_surface - d_bulk_ref)/d_bulk_ref * 100

relaxPct = 100 * (d_surface - d_bulk_ref) / d_bulk_ref;


%% ===== Print results =====
fprintf('Bulk reference spacing: %.6f Angstrom\n', d_bulk_ref);

ResultTable = table( ...
    (1:numel(d_surface))', ...
    d_surface(:), ...
    relaxPct(:), ...
    'VariableNames', ...
    {'InterlayerIndex_BottomToTop', ...
     'InterlayerSpacing_A', ...
     'Relaxation_Percent'});

disp(ResultTable);


%% ===== Plot preparation =====
% Reverse order: top free surface -> bottom free surface
relax_plot = flip(relaxPct);

nInterlayer = numel(relax_plot);
x = 1:nInterlayer;


%% ===== Figure =====
fig = figure('Color','w', ...
    'Position',[150 150 900 550]);

hold on;

% HDNNP 32-layer relaxation
plot(x, relax_plot, ...
    '-o', ...
    'Color', 'k', ...
    'LineWidth', 1.8, ...
    'MarkerSize', 6, ...
    'MarkerEdgeColor', 'k', ...
    'MarkerFaceColor', 'w');

% Zero relaxation reference
yline(0, 'k--', ...
    'LineWidth', 1.0, ...
    'HandleVisibility', 'off');


%% ===== Axis labels =====
xlabel('Interlayer index', ...
    'Interpreter', 'none', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 15);

ylabel('Interlayer relaxation, $\Delta d_{i,i+1}$ (\%)', ...
    'Interpreter', 'latex', ...
    'FontSize', 15);

%% ===== Axis settings =====
xlim([1 nInterlayer]);
xticks(1:2:nInterlayer);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14, ...
    'TickDir', 'in', ...
    'LineWidth', 1.2);
box on;

%% ===== Panel label =====
annotation(fig, 'textbox', [0.06 0.91 0.08 0.06], ...
    'String', '(a)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 15, ...
    'FontWeight', 'bold', ...
    'EdgeColor', 'none', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle');

%% ===== Export =====
% Vector PDF for thesis
exportgraphics(fig, ...
    'save/fig1_3_3_1_Zn_Surface_Relaxation_NNP32.pdf', ...
    'ContentType', 'vector');

% High-resolution PNG
exportgraphics(fig, ...
    'save/fig1_3_3_1_Zn_Surface_Relaxation_NNP32_600dpi.png', ...
    'Resolution', 600);


%% =========================================================
% Local functions
%% =========================================================

function z = read_z_lammps_data(filename)

    txt = readlines(filename);

    % Locate Atoms section
    idx = find(~cellfun('isempty', ...
        regexp(cellstr(strtrim(txt)), '^Atoms(\s|$)', 'once')), 1);

    assert(~isempty(idx), 'Atoms section not found.');

    raw = [];
    started = false;

    for i = idx+1:numel(txt)

        line = strtrim(txt(i));

        if strlength(line) == 0 || startsWith(line, "#")
            if started && strlength(line) == 0
                break;
            end
            continue;
        end

        vals = sscanf(line, '%f')';

        if numel(vals) < 6
            if started
                break;
            end
            continue;
        end

        raw = [raw; vals(1:6)]; %#ok<AGROW>
        started = true;

    end

    % atom_style charge:
    % id type q x y z
    z = raw(:,6);

end


function d = get_spacing(z, atomsPerLayer)

    z = sort(z);

    assert(mod(numel(z), atomsPerLayer) == 0, ...
        'Atom count is not divisible by atomsPerLayer.');

    nLayer = numel(z) / atomsPerLayer;

    layerCenter = zeros(nLayer,1);

    for L = 1:nLayer

        idx = (L-1)*atomsPerLayer + 1 : L*atomsPerLayer;

        layerCenter(L) = mean(z(idx));

    end

    d = diff(layerCenter);

end