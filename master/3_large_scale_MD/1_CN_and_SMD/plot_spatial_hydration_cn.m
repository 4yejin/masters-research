%% Spatial Variation of Zn2+ Hydration Coordination
% Analyzes Zn2+ hydration coordination under an external electric field.
% Groups trajectory data into spatial bins along the z-direction.
% Calculates average hydration coordination numbers within each bin.
% Uses absolute simulation-cell z-coordinates.

clear; clc; close all;

%% ===== 1. File path =====
base_dir = 'Z:/4_SIMPLE_NN/7_final_ver_1/5_largescale/2_efield/3_one_more';
file_evo = fullfile(base_dir, 'all_zn_evolution.txt');

if ~exist(file_evo, 'file')
    error('Data file not found: %s', file_evo);
end

%% ===== 2. Load data =====
% columns = [Z_coord, PE_atom, CN_H2O]
data_evo = load(file_evo);

Z_abs = data_evo(:,1);
CN_H2O = data_evo(:,3);

%% ===== 3. Coordinate range =====
z_plot_min = 5.0;
z_plot_max = 25.0;

% Approximate upper boundary of the Zn slab
z_boundary = 7.5;

plot_mask = Z_abs >= z_plot_min & Z_abs <= z_plot_max;

Z_plot = Z_abs(plot_mask);
CN_plot = CN_H2O(plot_mask);

fprintf('\n====================================================\n');
fprintf('Coordinate reference     : simulation-cell z-coordinate\n');
fprintf('Displayed z range        : %.1f ~ %.1f Å\n', z_plot_min, z_plot_max);
fprintf('Approx. Zn slab boundary : %.3f Å\n', z_boundary);
fprintf('====================================================\n\n');

%% ===== 4. Spatial-bin averaged CN =====
bin_width = 0.25;
z_edges = z_plot_min:bin_width:z_plot_max;

if z_edges(end) < z_plot_max
    z_edges(end+1) = z_plot_max;
end

z_centers = (z_edges(1:end-1) + z_edges(2:end)) / 2;

CN_mean = nan(size(z_centers));
N_bin = zeros(size(z_centers));

for i = 1:length(z_centers)
    if i < length(z_centers)
        idx = Z_plot >= z_edges(i) & Z_plot < z_edges(i+1);
    else
        idx = Z_plot >= z_edges(i) & Z_plot <= z_edges(i+1);
    end

    N_bin(i) = sum(idx);

    if N_bin(i) > 0
        CN_mean(i) = mean(CN_plot(idx));
    end
end

valid = ~isnan(CN_mean);

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';
labelSize = 13;
tickSize = 11;
legendSize = 10;
axisWidth = 1.2;

c_Avg = '#0072B2';
c_Raw = [0.75 0.75 0.75];

%% ===== 6. Figure =====
fig = figure('Color','w','Units','centimeters','Position',[2 2 18 12]);

ax = axes('Parent',fig,'Units','normalized','Position',[0.14 0.15 0.74 0.80]);
hold(ax,'on');

scatter(ax, Z_plot, CN_plot, 14, ...
    'MarkerFaceColor',c_Raw, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.25, ...
    'DisplayName','Raw trajectory');

plot(ax, z_centers(valid), CN_mean(valid), '-', ...
    'Color',c_Avg, ...
    'LineWidth',2.0, ...
    'DisplayName','Average CN');

xline(ax, z_boundary, '--k', ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');

xlabel(ax, 'z-position, z (Å)', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

ylabel(ax, 'Coordination number, N_{H_2O}', ...
    'Interpreter','tex', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

xlim(ax, [z_plot_min z_plot_max]);
ylim(ax, [0 7]);

xticks(ax, 5:5:25);
yticks(ax, 0:1:7);

set(ax, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'Box','on', ...
    'TickDir','in', ...
    'XMinorTick','off', ...
    'YMinorTick','off');

legend(ax, ...
    'Location','southeast', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Interpreter','none', ...
    'Box','off');

% Direction toward Zn surface
annotation(fig,'arrow',[0.77 0.62],[0.87 0.87], ...
    'Color',[0.25 0.25 0.25], ...
    'LineStyle','-', ...
    'LineWidth',1.2, ...
    'HeadLength',7, ...
    'HeadWidth',7);

text(ax,19.75,6.55,'Toward Zn surface', ...
    'FontName',fontName, ...
    'FontSize',10, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'Color',[0.25 0.25 0.25]);

ax.Toolbar.Visible = 'off';
grid(ax,'off');
hold(ax,'off');

%% ===== 7. Export =====
drawnow;

exportgraphics(fig, 'save/fig13_4_3_a_spatial_hydration_coordination.pdf', 'ContentType','vector');
exportgraphics(fig, 'save/fig13_4_3_a_spatial_hydration_coordination_600dpi.png', 'Resolution',600);