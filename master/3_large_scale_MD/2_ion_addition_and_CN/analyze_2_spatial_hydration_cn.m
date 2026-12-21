%% Spatial Zn2+ Hydration Coordination Analysis
% Loads preprocessed coordination data from multiple electric-field trajectories.
% Calculates spatial-bin averages, standard deviations, and sample counts.
% Compares combined and individual trajectory profiles.
% Automatically determines the displayed z-coordinate range.
% Exports numerical results and visualization figures.

clear; clc; close all;

%% ===== 1. Path =====
base_dir = 'Z:/4_SIMPLE_NN/7_final_ver_1/6_largescale_2/z_new_2/_only_dump_for_presentation_42_5_7';
parsed_dir = fullfile(base_dir, 'parsed_CN');

if ~exist(parsed_dir,'dir')
    error('parsed_CN folder not found: %s', parsed_dir);
end

files = dir(fullfile(parsed_dir, '*_efield_CN.mat'));

if isempty(files)
    error('No parsed efield MAT files found.');
end

%% ===== 2. Sort files by leading number =====
file_numbers = nan(length(files),1);

for i = 1:length(files)
    token = regexp(files(i).name, '^(\d+)_', 'tokens', 'once');

    if ~isempty(token)
        file_numbers(i) = str2double(token{1});
    else
        file_numbers(i) = inf;
    end
end

[~,order] = sort(file_numbers);
files = files(order);

fprintf('\n============================================================\n');
fprintf('Parsed files selected\n');
fprintf('============================================================\n');

for i = 1:length(files)
    fprintf('[%02d] %s\n', i, files(i).name);
end

fprintf('============================================================\n\n');

%% ===== 3. Basic analysis settings =====

% Left side of displayed z-coordinate range
z_plot_min = 5.0;

% Approximate initial upper boundary of Zn slab
z_boundary = 7.5;

% Spatial bin width
bin_width = 0.25;

%% ===== 4. Load parsed data =====

Z_all_raw = [];
CN_all_raw = [];

Z_file_raw = cell(length(files),1);
CN_file_raw = cell(length(files),1);

for f = 1:length(files)

    file_path = fullfile(parsed_dir, files(f).name);

    fprintf('[%02d/%02d] Loading: %s\n', ...
        f, length(files), files(f).name);

    S = load(file_path);

    if ~isfield(S,'z_all') || ~isfield(S,'CN_all')
        error('Required variables not found in %s', files(f).name);
    end

    z = S.z_all;
    cn = S.CN_all;

    % Remove only non-finite values at this stage
    valid = isfinite(z) & isfinite(cn);

    z = z(valid);
    cn = cn(valid);

    Z_file_raw{f} = z;
    CN_file_raw{f} = cn;

    Z_all_raw = [Z_all_raw; z];
    CN_all_raw = [CN_all_raw; cn];

    fprintf('    Total Zn2+ records : %d\n', length(cn));

    if ~isempty(cn)
        fprintf('    Raw z range        : %.3f -> %.3f Å\n', ...
            min(z), max(z));
    end

    fprintf('\n');

end

if isempty(Z_all_raw)
    error('No valid Zn2+ data were found.');
end

%% ===== 5. Automatically determine x-axis maximum =====

z_data_max = max(Z_all_raw);

% Round upward to nearest 0.5 Å
z_plot_max = ceil(z_data_max * 2) / 2;

if z_plot_max <= z_plot_min
    error('Automatically determined z_plot_max is invalid.');
end

fprintf('============================================================\n');
fprintf('Automatic z-axis range determination\n');
fprintf('============================================================\n');
fprintf('Minimum displayed z       : %.3f Å\n', z_plot_min);
fprintf('Maximum observed Zn2+ z   : %.3f Å\n', z_data_max);
fprintf('Maximum displayed z       : %.3f Å\n', z_plot_max);
fprintf('Reference Zn boundary     : %.3f Å\n', z_boundary);
fprintf('============================================================\n\n');

%% ===== 6. Apply displayed z-range =====

Z_all = [];
CN_all_combined = [];
FileID_all = [];

Z_file = cell(length(files),1);
CN_file = cell(length(files),1);

for f = 1:length(files)

    z = Z_file_raw{f};
    cn = CN_file_raw{f};

    valid = ...
        z >= z_plot_min & ...
        z <= z_plot_max;

    z = z(valid);
    cn = cn(valid);

    Z_file{f} = z;
    CN_file{f} = cn;

    Z_all = [Z_all; z];
    CN_all_combined = [CN_all_combined; cn];
    FileID_all = [FileID_all; repmat(f,length(z),1)];

    fprintf('[%02d] %s\n', f, files(f).name);
    fprintf('    Zn2+ samples used : %d\n', length(cn));

    if ~isempty(cn)
        fprintf('    Mean CN           : %.3f\n', mean(cn));
        fprintf('    Used z range      : %.3f -> %.3f Å\n', ...
            min(z), max(z));
    end

    fprintf('\n');

end

%% ===== 7. Spatial bins =====

z_edges = z_plot_min:bin_width:z_plot_max;

if z_edges(end) < z_plot_max
    z_edges(end+1) = z_plot_max;
end

z_centers = (z_edges(1:end-1) + z_edges(2:end))/2;

%% ===== 8. Combined spatial-bin average =====

CN_mean = nan(size(z_centers));
CN_std = nan(size(z_centers));
N_bin = zeros(size(z_centers));

for i = 1:length(z_centers)

    if i < length(z_centers)

        idx = ...
            Z_all >= z_edges(i) & ...
            Z_all < z_edges(i+1);

    else

        idx = ...
            Z_all >= z_edges(i) & ...
            Z_all <= z_edges(i+1);

    end

    N_bin(i) = sum(idx);

    if N_bin(i) > 0
        CN_mean(i) = mean(CN_all_combined(idx));
        CN_std(i) = std(CN_all_combined(idx));
    end

end

valid_combined = ~isnan(CN_mean);

%% ===== 9. Print combined result =====

fprintf('============================================================\n');
fprintf('Combined spatial CN analysis\n');
fprintf('============================================================\n');
fprintf('Coordinate reference     : simulation-cell z-coordinate\n');
fprintf('Displayed z range        : %.2f -> %.2f Å\n', ...
    z_plot_min, z_plot_max);
fprintf('Maximum observed Zn2+ z  : %.3f Å\n', z_data_max);
fprintf('Approx. Zn slab boundary : %.3f Å\n', z_boundary);
fprintf('Bin width                : %.2f Å\n', bin_width);
fprintf('Total Zn2+ observations  : %d\n', length(CN_all_combined));
fprintf('Overall mean CN          : %.3f\n', mean(CN_all_combined));
fprintf('============================================================\n\n');

fprintf(' z-position(Å)      Mean CN       SD        N\n');
fprintf('-------------------------------------------------\n');

for i = find(valid_combined)

    fprintf('   %6.3f           %6.3f      %6.3f    %d\n', ...
        z_centers(i), ...
        CN_mean(i), ...
        CN_std(i), ...
        N_bin(i));

end

%% ===== 10. Save combined numerical result =====

result_table = table( ...
    z_centers(valid_combined)', ...
    CN_mean(valid_combined)', ...
    CN_std(valid_combined)', ...
    N_bin(valid_combined)', ...
    'VariableNames', ...
    {'Z_A','Mean_CN','SD_CN','N'});

writetable(result_table, ...
    'save/ongoing_2_cn_combined.txt', ...
    'Delimiter','tab');

%% ===== 11. Figure settings =====

fontName = 'Times New Roman';

labelSize = 13;
tickSize = 11;
legendSize = 10;

axisWidth = 1.2;

c_Avg = '#0072B2';
c_Raw = [0.75 0.75 0.75];

%% ========================================================================
% Figure 1 - Combined trajectories
%%% ========================================================================

fig1 = figure( ...
    'Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 18 12]);

ax1 = axes( ...
    'Parent',fig1, ...
    'Units','normalized', ...
    'Position',[0.14 0.15 0.74 0.80]);

hold(ax1,'on');

%% ===== Raw points only for display =====

maxScatterPoints = 30000;

if length(Z_all) > maxScatterPoints

    scatter_step = ceil(length(Z_all)/maxScatterPoints);
    scatter_idx = 1:scatter_step:length(Z_all);

else

    scatter_idx = 1:length(Z_all);

end

scatter(ax1, ...
    Z_all(scatter_idx), ...
    CN_all_combined(scatter_idx), ...
    14, ...
    'MarkerFaceColor',c_Raw, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.15, ...
    'DisplayName','Zn^{2+} trajectory');

%% ===== Spatial-bin averaged CN =====

plot(ax1, ...
    z_centers(valid_combined), ...
    CN_mean(valid_combined), ...
    '-', ...
    'Color',c_Avg, ...
    'LineWidth',2.0, ...
    'DisplayName','Average CN');

%% ===== Reference Zn surface =====

xline(ax1, ...
    z_boundary, ...
    '--k', ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');

%% ===== Axis labels =====

xlabel(ax1, ...
    'z-position, z (Å)', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

ylabel(ax1, ...
    'Coordination number, N_{H_2O}', ...
    'Interpreter','tex', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

%% ===== Axis range =====

xlim(ax1,[z_plot_min z_plot_max]);
ylim(ax1,[0 7]);

% Automatic x ticks at 5 Å interval
xtick_start = ceil(z_plot_min/5)*5;
xtick_end = floor(z_plot_max/5)*5;

xticks(ax1,xtick_start:5:xtick_end);
yticks(ax1,0:1:7);

%% ===== Axis style =====

set(ax1, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'Box','on', ...
    'TickDir','in', ...
    'XMinorTick','off', ...
    'YMinorTick','off');

legend(ax1, ...
    'Location','southeast', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Interpreter','tex', ...
    'Box','off');

%% ===== Direction toward Zn surface =====

annotation(fig1,'arrow', ...
    [0.77 0.62], ...
    [0.87 0.87], ...
    'Color',[0.25 0.25 0.25], ...
    'LineStyle','-', ...
    'LineWidth',1.2, ...
    'HeadLength',7, ...
    'HeadWidth',7);

text(ax1, ...
    z_plot_min + 0.74*(z_plot_max-z_plot_min), ...
    6.55, ...
    'Toward Zn surface', ...
    'FontName',fontName, ...
    'FontSize',10, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'Color',[0.25 0.25 0.25]);

ax1.Toolbar.Visible = 'off';

grid(ax1,'off');
hold(ax1,'off');

%% ===== Export Figure 1 =====

drawnow;

exportgraphics(fig1, ...
    'save/ongoing_2_cn_combined.pdf', ...
    'ContentType','vector');

exportgraphics(fig1, ...
    'save/ongoing_2_cn_combined_600dpi.png', ...
    'Resolution',600);

%% ========================================================================
% Figure 2 - Individual electric-field trajectories
%%% ========================================================================

fig2 = figure( ...
    'Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 20 15]);

t = tiledlayout(fig2,2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for f = 1:min(length(files),4)

    ax = nexttile(t);
    hold(ax,'on');

    z = Z_file{f};
    cn = CN_file{f};

    CN_mean_file = nan(size(z_centers));
    N_bin_file = zeros(size(z_centers));

    %% ===== Individual spatial-bin average =====

    for i = 1:length(z_centers)

        if i < length(z_centers)

            idx = ...
                z >= z_edges(i) & ...
                z < z_edges(i+1);

        else

            idx = ...
                z >= z_edges(i) & ...
                z <= z_edges(i+1);

        end

        N_bin_file(i) = sum(idx);

        if N_bin_file(i) > 0
            CN_mean_file(i) = mean(cn(idx));
        end

    end

    valid_file = ~isnan(CN_mean_file);

    %% ===== Plot =====

    plot(ax, ...
        z_centers(valid_file), ...
        CN_mean_file(valid_file), ...
        '-', ...
        'Color',c_Avg, ...
        'LineWidth',2.0);

    %% ===== Reference Zn surface =====

    xline(ax, ...
        z_boundary, ...
        '--k', ...
        'LineWidth',1.0, ...
        'HandleVisibility','off');

    %% ===== Axis =====

    xlim(ax,[z_plot_min z_plot_max]);
    ylim(ax,[0 7]);

    xticks(ax,xtick_start:5:xtick_end);
    yticks(ax,0:1:7);

    set(ax, ...
        'FontName',fontName, ...
        'FontSize',tickSize, ...
        'LineWidth',axisWidth, ...
        'Box','on', ...
        'TickDir','in', ...
        'XMinorTick','off', ...
        'YMinorTick','off');

    %% ===== Panel label =====

    text(ax,0.03,0.95, ...
        sprintf('(%c)',char('a'+f-1)), ...
        'Units','normalized', ...
        'FontName',fontName, ...
        'FontSize',12, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','top');

    %% ===== File name =====

    name_display = erase(files(f).name,'_CN.mat');

    text(ax,0.97,0.95, ...
        strrep(name_display,'_','\_'), ...
        'Units','normalized', ...
        'Interpreter','tex', ...
        'FontName',fontName, ...
        'FontSize',9, ...
        'HorizontalAlignment','right', ...
        'VerticalAlignment','top');

    ax.Toolbar.Visible = 'off';

    grid(ax,'off');
    hold(ax,'off');

end

%% ===== Common labels =====

xlabel(t, ...
    'z-position, z (Å)', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

ylabel(t, ...
    'Coordination number, N_{H_2O}', ...
    'Interpreter','tex', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

%% ===== Export Figure 2 =====

drawnow;

exportgraphics(fig2, ...
    'save/ongoing_2_cn_each.pdf', ...
    'ContentType','vector');

exportgraphics(fig2, ...
    'save/ongoing_2_cn_each_600dpi.png', ...
    'Resolution',600);

%% ========================================================================
% Figure 3 - Presentation version (zoomed combined trajectory, 5-25 Å)
%%% ========================================================================

z_pres_min = 5.0;
z_pres_max = 25.0;

fig3 = figure( ...
    'Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 18 12]);

ax3 = axes( ...
    'Parent',fig3, ...
    'Units','normalized', ...
    'Position',[0.14 0.15 0.74 0.80]);

hold(ax3,'on');

%% ===== Raw points only for display =====
scatter(ax3, ...
    Z_all(scatter_idx), ...
    CN_all_combined(scatter_idx), ...
    14, ...
    'MarkerFaceColor',c_Raw, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.15, ...
    'DisplayName','Zn^{2+} trajectory');

%% ===== Spatial-bin averaged CN =====
plot(ax3, ...
    z_centers(valid_combined), ...
    CN_mean(valid_combined), ...
    '-', ...
    'Color',c_Avg, ...
    'LineWidth',2.0, ...
    'DisplayName','Average CN');

%% ===== Reference Zn surface =====
xline(ax3, ...
    z_boundary, ...
    '--k', ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');

%% ===== Axis labels =====
xlabel(ax3, ...
    'z-position, z (Å)', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

ylabel(ax3, ...
    'Coordination number, N_{H_2O}', ...
    'Interpreter','tex', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

%% ===== Axis range =====
xlim(ax3,[z_pres_min z_pres_max]);
ylim(ax3,[0 7]);

xticks(ax3,5:5:25);
yticks(ax3,0:1:7);

%% ===== Axis style =====
set(ax3, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'Box','on', ...
    'TickDir','in', ...
    'XMinorTick','off', ...
    'YMinorTick','off');

legend(ax3, ...
    'Location','southeast', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Interpreter','tex', ...
    'Box','off');

%% ===== Direction toward Zn surface =====
annotation(fig3,'arrow', ...
    [0.77 0.62], ...
    [0.87 0.87], ...
    'Color',[0.25 0.25 0.25], ...
    'LineStyle','-', ...
    'LineWidth',1.2, ...
    'HeadLength',7, ...
    'HeadWidth',7);

text(ax3, ...
    z_pres_min + 0.74*(z_pres_max-z_pres_min), ...
    6.55, ...
    'Toward Zn surface', ...
    'FontName',fontName, ...
    'FontSize',10, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'Color',[0.25 0.25 0.25]);

ax3.Toolbar.Visible = 'off';

grid(ax3,'off');
hold(ax3,'off');

%% ===== Export Figure 3 =====
drawnow;

exportgraphics(fig3, ...
    'save/ongoing_2_cn_presentation.pdf', ...
    'ContentType','vector');

exportgraphics(fig3, ...
    'save/ongoing_2_cn_presentation_600dpi.png', ...
    'Resolution',600);