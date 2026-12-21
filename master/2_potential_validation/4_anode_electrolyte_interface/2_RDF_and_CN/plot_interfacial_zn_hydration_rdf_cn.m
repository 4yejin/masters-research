%% Interfacial Zn2+ Hydration Structure - AIMD vs HDNNP
% Calculates time-averaged Zn-Ow and Zn-H RDFs and coordination numbers.
% Identifies the first minimum of the Zn-Ow RDF.
% Evaluates Zn-Ow coordination numbers using RDF minima and a fixed cutoff.
% Applies smoothing for visualization only.
clear; clc; close all;

%% ===== 1. Path settings =====
base_dir = "Z:/4_SIMPLE_NN/7_final_ver_1/4_interface_zn_elec/3_new_rdf_cn_msd";

file_AIMD = fullfile(base_dir,"1_aimd/rerun/znrdf_rerun");
file_HDNNP = fullfile(base_dir,"2_nnp/1_rdf_cn/1_shortsmall/rerun/znrdf_rerun_2");

num_bins = 550;

%% ===== 2. Data loading and averaging =====
% LAMMPS compute rdf output
% col 2 = r
% col 3 = Zn-H RDF
% col 4 = Zn-H cumulative CN
% col 5 = Zn-Ow RDF
% col 6 = Zn-Ow cumulative CN

fprintf('Loading and averaging RDF/CN data...\n');

[r_AIMD,rdf_H_AIMD_raw,rdf_O_AIMD_raw,cn_H_AIMD_raw,cn_O_AIMD_raw] = ...
    load_and_average_rdf_cn(file_AIMD,num_bins);

[r_HDNNP,rdf_H_HDNNP_raw,rdf_O_HDNNP_raw,cn_H_HDNNP_raw,cn_O_HDNNP_raw] = ...
    load_and_average_rdf_cn(file_HDNNP,num_bins);

fprintf('Data processing completed.\n');

%% ===== 3. RDF smoothing =====
% Smoothing is used only for visualization.
% Raw RDF/CN values are used for quantitative analysis.

smooth_window = 5;

rdf_H_AIMD_plot = rdf_H_AIMD_raw;
rdf_O_AIMD_plot = rdf_O_AIMD_raw;

rdf_H_HDNNP_plot = rdf_H_HDNNP_raw;
rdf_O_HDNNP_plot = rdf_O_HDNNP_raw;

if smooth_window > 0
    rdf_H_AIMD_plot = smoothdata(rdf_H_AIMD_raw,'gaussian',smooth_window);
    rdf_O_AIMD_plot = smoothdata(rdf_O_AIMD_raw,'gaussian',smooth_window);

    rdf_H_HDNNP_plot = smoothdata(rdf_H_HDNNP_raw,'gaussian',smooth_window);
    rdf_O_HDNNP_plot = smoothdata(rdf_O_HDNNP_raw,'gaussian',smooth_window);
end

%% ===== 4. Zn-Ow first minimum and CN =====
rmin_search = [2.3 3.3];

% AIMD
mask_AIMD = r_AIMD>=rmin_search(1) & r_AIMD<=rmin_search(2);
idx_list_AIMD = find(mask_AIMD);

assert(~isempty(idx_list_AIMD),'No AIMD data in the selected range.');

[~,local_idx_AIMD] = min(rdf_O_AIMD_raw(mask_AIMD));
idx_min_AIMD = idx_list_AIMD(local_idx_AIMD);

rmin_O_AIMD = r_AIMD(idx_min_AIMD);
CN_O_AIMD = cn_O_AIMD_raw(idx_min_AIMD);

% HDNNP
mask_HDNNP = r_HDNNP>=rmin_search(1) & r_HDNNP<=rmin_search(2);
idx_list_HDNNP = find(mask_HDNNP);

assert(~isempty(idx_list_HDNNP),'No HDNNP data in the selected range.');

[~,local_idx_HDNNP] = min(rdf_O_HDNNP_raw(mask_HDNNP));
idx_min_HDNNP = idx_list_HDNNP(local_idx_HDNNP);

rmin_O_HDNNP = r_HDNNP(idx_min_HDNNP);
CN_O_HDNNP = cn_O_HDNNP_raw(idx_min_HDNNP);

%% ===== 5. CN results =====
[~,idx_AIMD_3A] = min(abs(r_AIMD-3.0));
[~,idx_HDNNP_3A] = min(abs(r_HDNNP-3.0));

fprintf('\n===== Interfacial Zn-Ow First-Shell Analysis =====\n');

fprintf('AIMD  : r_min = %.3f Å, CN = %.3f\n', ...
    rmin_O_AIMD,CN_O_AIMD);

fprintf('HDNNP : r_min = %.3f Å, CN = %.3f\n', ...
    rmin_O_HDNNP,CN_O_HDNNP);

fprintf('\n===== Fixed 3.0 Å Cutoff =====\n');

fprintf('AIMD  : CN = %.3f\n',cn_O_AIMD_raw(idx_AIMD_3A));
fprintf('HDNNP : CN = %.3f\n',cn_O_HDNNP_raw(idx_HDNNP_3A));

fprintf('===============================================\n\n');

%% ===== 6. Figure settings =====
fontName = 'Times New Roman';

labelSize = 12;
tickSize = 11;
legendSize = 10;

axisWidth = 1.0;

lw_AIMD = 1.5;
lw_HDNNP = 1.7;

c_O = '#0072B2';
c_H = '#CC79A7';

%% ===== 7. Interfacial Zn-Ow and Zn-H RDF =====
fig = figure('Color','w','Position',[150 150 900 550]);

ax = axes('Parent',fig);
hold(ax,'on');

% AIMD: dashed
plot(ax,r_AIMD,rdf_O_AIMD_plot,'--', ...
    'Color',c_O,'LineWidth',lw_AIMD, ...
    'DisplayName','Zn-O_w (AIMD)');

plot(ax,r_AIMD,rdf_H_AIMD_plot,'--', ...
    'Color',c_H,'LineWidth',lw_AIMD, ...
    'DisplayName','Zn-H   (AIMD)');

% HDNNP: solid
plot(ax,r_HDNNP,rdf_O_HDNNP_plot,'-', ...
    'Color',c_O,'LineWidth',lw_HDNNP, ...
    'DisplayName','Zn-O_w (HDNNP)');

plot(ax,r_HDNNP,rdf_H_HDNNP_plot,'-', ...
    'Color',c_H,'LineWidth',lw_HDNNP, ...
    'DisplayName','Zn-H   (HDNNP)');

%% ===== 8. Axis formatting =====
xlabel(ax,'Distance, r (Å)', ...
    'Interpreter','none','FontName',fontName,'FontSize',labelSize);

ylabel(ax,'Radial distribution function, g(r)', ...
    'Interpreter','none','FontName',fontName,'FontSize',labelSize);

xlim(ax,[1.5 5.5]);
ylim(ax,[0 16]);

xticks(ax,1.5:0.5:5.5);

set(ax,'FontName',fontName,'FontSize',tickSize, ...
    'LineWidth',axisWidth,'Box','on','TickDir','in', ...
    'XMinorTick','off','YMinorTick','off');

legend(ax,'Location','northeast', ...
    'FontName',fontName,'FontSize',legendSize, ...
    'Interpreter','tex','Box','off');

ax.Toolbar.Visible = 'off';
grid(ax,'off');
hold(ax,'off');

%% ===== 9. Export =====
drawnow;

exportgraphics(fig,'save/fig12_4_2_3_b_interfacial_zn_hydration_rdf.pdf','ContentType','vector');
exportgraphics(fig,'save/fig12_4_2_3_b_interfacial_zn_hydration_rdf_600dpi.png','Resolution',600);

%% ========================================================================
% Local function: RDF/CN loading and time averaging
%% ========================================================================

function [r,rdf_H,rdf_O,cn_H,cn_O] = load_and_average_rdf_cn(file_path,num_bins)

    if ~isfile(file_path)
        error("File not found: %s",file_path);
    end

    raw_data = readmatrix(file_path);
    raw_data(any(isnan(raw_data),2),:) = [];

    if size(raw_data,2)<6
        error("Required RDF/CN columns are missing: %s",file_path);
    end

    if mod(size(raw_data,1),num_bins)~=0
        error("Data length is not divisible by num_bins=%d.\nFile: %s", ...
            num_bins,file_path);
    end

    num_frames = size(raw_data,1)/num_bins;

    % Radial distance
    r = raw_data(1:num_bins,2);

    % Time-averaged RDF
    rdf_H = mean(reshape(raw_data(:,3),num_bins,num_frames),2);
    rdf_O = mean(reshape(raw_data(:,5),num_bins,num_frames),2);

    % Time-averaged cumulative CN
    cn_H = mean(reshape(raw_data(:,4),num_bins,num_frames),2);
    cn_O = mean(reshape(raw_data(:,6),num_bins,num_frames),2);

end