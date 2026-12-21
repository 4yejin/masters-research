%% Zn2+ Hydration Structure - AIMD vs HDNNP
% Compares Zn-Ow and Zn-H radial distribution functions.
% Identifies the first minimum of the Zn-Ow RDF.
% Evaluates Zn-Ow coordination numbers using RDF minima and a fixed cutoff.
% Applies smoothing for visualization only.

clear; clc; close all;

%% ===== 1. Data loading =====
d_NVT = readmatrix("Z:/4_SIMPLE_NN/7_final_ver_1/3_elec_bulk/4_aimd_size_rdf_cn/3_nvt_nvt_cut/rerun/znrdf_rerun");
d_AIMD = readmatrix("Z:/4_SIMPLE_NN/7_final_ver_1/3_elec_bulk/0_1_rdf_cn_AIMD/remove_front_500step/divisionO/znrdf_rerun");

d_NVT(any(isnan(d_NVT),2),:) = [];
d_AIMD(any(isnan(d_AIMD),2),:) = [];

assert(size(d_NVT,2)>=6 && size(d_AIMD,2)>=6, 'RDF/CN columns are missing.');

% Distance
t_NVT = d_NVT(:,2);
t_AIMD = d_AIMD(:,2);

% RDF
rdf_ZnH_NVT = d_NVT(:,3);
rdf_ZnO_NVT = d_NVT(:,5);

rdf_ZnH_AIMD = d_AIMD(:,3);
rdf_ZnO_AIMD = d_AIMD(:,5);

% Cumulative coordination number
cn_ZnH_NVT = d_NVT(:,4);
cn_ZnO_NVT = d_NVT(:,6);

cn_ZnH_AIMD = d_AIMD(:,4);
cn_ZnO_AIMD = d_AIMD(:,6);

%% ===== 2. Smoothing for visualization only =====
smooth_window_nnp = 5;
smooth_window_aimd = 5;

rdf_ZnH_NVT_s = smoothdata(rdf_ZnH_NVT,'movmean',smooth_window_nnp);
rdf_ZnO_NVT_s = smoothdata(rdf_ZnO_NVT,'movmean',smooth_window_nnp);

rdf_ZnH_AIMD_s = smoothdata(rdf_ZnH_AIMD,'movmean',smooth_window_aimd);
rdf_ZnO_AIMD_s = smoothdata(rdf_ZnO_AIMD,'movmean',smooth_window_aimd);

%% ===== 3. Zn-Ow first minimum and CN =====
% Use unsmoothed RDF and cumulative CN
rmin_search = [2.3 3.3];

% HDNNP
mask_NVT = t_NVT>=rmin_search(1) & t_NVT<=rmin_search(2);
idx_list_NVT = find(mask_NVT);
assert(~isempty(idx_list_NVT), 'No HDNNP data in first-minimum search range.');

[~,local_idx_NVT] = min(rdf_ZnO_NVT(mask_NVT));
idx_min_NVT = idx_list_NVT(local_idx_NVT);

rmin_ZnO_NVT = t_NVT(idx_min_NVT);
CN_ZnO_NVT = cn_ZnO_NVT(idx_min_NVT);

% AIMD
mask_AIMD = t_AIMD>=rmin_search(1) & t_AIMD<=rmin_search(2);
idx_list_AIMD = find(mask_AIMD);
assert(~isempty(idx_list_AIMD), 'No AIMD data in first-minimum search range.');

[~,local_idx_AIMD] = min(rdf_ZnO_AIMD(mask_AIMD));
idx_min_AIMD = idx_list_AIMD(local_idx_AIMD);

rmin_ZnO_AIMD = t_AIMD(idx_min_AIMD);
CN_ZnO_AIMD = cn_ZnO_AIMD(idx_min_AIMD);

%% ===== 4. Coordination number results =====
fprintf('\n===== Zn-Ow First-Shell Analysis =====\n');
fprintf('AIMD  : r_min = %.3f Å, CN = %.3f\n',rmin_ZnO_AIMD,CN_ZnO_AIMD);
fprintf('HDNNP : r_min = %.3f Å, CN = %.3f\n',rmin_ZnO_NVT,CN_ZnO_NVT);

% Fixed 3.0 Å cutoff comparison
[~,idx_NVT_3A] = min(abs(t_NVT-3.0));
[~,idx_AIMD_3A] = min(abs(t_AIMD-3.0));

fprintf('\n===== Fixed 3.0 Å Cutoff =====\n');
fprintf('AIMD  : CN = %.3f\n',cn_ZnO_AIMD(idx_AIMD_3A));
fprintf('HDNNP : CN = %.3f\n',cn_ZnO_NVT(idx_NVT_3A));
fprintf('=======================================\n\n');

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';
labelSize = 12;
tickSize = 11;
legendSize = 10;

axisWidth = 1.0;
lw_AIMD = 1.5;
lw_HDNNP = 1.7;

c_ZnO = '#0072B2';
c_ZnH = '#CC79A7';

%% ===== 6. Zn-Ow and Zn-H RDF =====
fig = figure('Color','w','Position',[150 150 900 550]);
ax = axes('Parent',fig);
hold(ax,'on');

% AIMD: dashed lines
plot(ax,t_AIMD,rdf_ZnO_AIMD_s,'--', ...
    'Color',c_ZnO, ...
    'LineWidth',lw_AIMD, ...
    'DisplayName','Zn-O_w (AIMD)');

plot(ax,t_AIMD,rdf_ZnH_AIMD_s,'--', ...
    'Color',c_ZnH, ...
    'LineWidth',lw_AIMD, ...
    'DisplayName','Zn-H   (AIMD)');

% HDNNP: solid lines
plot(ax,t_NVT,rdf_ZnO_NVT_s,'-', ...
    'Color',c_ZnO, ...
    'LineWidth',lw_HDNNP, ...
    'DisplayName','Zn-O_w (HDNNP)');

plot(ax,t_NVT,rdf_ZnH_NVT_s,'-', ...
    'Color',c_ZnH, ...
    'LineWidth',lw_HDNNP, ...
    'DisplayName','Zn-H   (HDNNP)');

%% ===== Axis labels =====
xlabel(ax,'Distance (Å)', ...
    'FontName',fontName, ...
    'FontSize',labelSize, ...
    'Interpreter','none');

ylabel(ax,'Radial distribution function, g(r)', ...
    'FontName',fontName, ...
    'FontSize',labelSize, ...
    'Interpreter','none');

%% ===== Axis limits =====
xlim(ax,[1.5 5.5]);
ylim(ax,[0 16]);

%% ===== Axis appearance =====
set(ax, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'TickDir','in', ...
    'Box','on', ...
    'XMinorTick','off', ...
    'YMinorTick','off');

%% ===== Legend =====
legend(ax, ...
    'Location','northeast', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Box','off', ...
    'Interpreter','tex');

ax.Toolbar.Visible = 'off';
grid(ax,'off');

%% ===== 7. Export =====
drawnow;

exportgraphics(fig,'save/fig7_4_2_2_1_b_zn_hydration_rdf.pdf','ContentType','vector');
exportgraphics(fig,'save/fig7_4_2_2_1_b_zn_hydration_rdf_600dpi.png','Resolution',600);