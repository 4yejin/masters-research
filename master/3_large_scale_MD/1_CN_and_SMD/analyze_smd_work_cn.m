%% SMD Pulling Work and Zn2+ Hydration Coordination
% Synchronizes SMD pulling work and coordination data by timestep.
% Extracts the position and hydration coordination of a selected Zn ion.
% Applies moving-average smoothing to the synchronized trajectory.
% Evaluates the maximum smoothed pulling work within a selected z-range.
% Uses absolute simulation-cell z-coordinates without re-zeroing.

clear; clc; close all;

%% 1. File paths and settings
target_id = 389;
base_dir = sprintf('Z:/4_SIMPLE_NN/7_final_ver_1/5_largescale/3_smd/1_until_7_5/%d',target_id);
file_smd = fullfile(base_dir,'smd_pmf_data.txt');
file_dump = fullfile(base_dir,'dump_unwrapped');

valid_step = inf;
z_surface_abs = 7.5;      % Approximate upper boundary of Zn slab (Å)
z_view_min_abs = 7.0;     % Display and maximum-search range (Å)
z_view_max_abs = 12.0;
window_size = 150;        % Moving-average window (data points)

if ~isfile(file_smd), error('SMD file not found: %s',file_smd); end
if ~isfile(file_dump), error('Dump file not found: %s',file_dump); end

%% 2. Load and synchronize the full trajectory
smd_data = readmatrix(file_smd,'NumHeaderLines',2);
smd_step = smd_data(:,1);
smd_work = smd_data(:,4);

[dump_step,dump_z,dump_cn] = extract_target_from_dump(file_dump,target_id);
[common_steps,idx_smd,idx_dump] = intersect(smd_step,dump_step);

idx_valid = common_steps <= valid_step;
if ~any(idx_valid), error('No matching timesteps found.'); end

raw_steps = common_steps(idx_valid);
raw_Z_abs = dump_z(idx_dump(idx_valid));
raw_CN = dump_cn(idx_dump(idx_valid));
raw_work = smd_work(idx_smd(idx_valid));
raw_work = raw_work - raw_work(1);

z_pull_end_abs = raw_Z_abs(end);

%% 3. Smooth the entire synchronized trajectory
Z_abs_smooth = smoothdata(raw_Z_abs,'movmean',window_size);
work_smooth = smoothdata(raw_work,'movmean',window_size);
CN_smooth = smoothdata(raw_CN,'movmean',window_size);

%% 4. Select the 7-12 Å region
view_mask = Z_abs_smooth >= z_view_min_abs & Z_abs_smooth <= z_view_max_abs;
Z_plot = Z_abs_smooth(view_mask);
work_plot = work_smooth(view_mask);
CN_plot = CN_smooth(view_mask);

if isempty(Z_plot)
    error('No SMD data within %.1f-%.1f Å.', z_view_min_abs, z_view_max_abs);
end

[max_work,max_idx] = max(work_plot);
z_max_work = Z_plot(max_idx);

fprintf('\n=================================================\n');
fprintf('Target Zn ID              : %d\n',target_id);
fprintf('Coordinate reference      : Absolute simulation-cell z\n');
fprintf('Approximate Zn boundary   : %.3f Å\n',z_surface_abs);
fprintf('Actual trajectory endpoint: %.3f Å\n',z_pull_end_abs);
fprintf('Displayed z range         : %.1f - %.1f Å\n',z_view_min_abs,z_view_max_abs);
fprintf('Matched timesteps         : %d\n',numel(raw_steps));
fprintf('Moving-average window     : %d points\n',window_size);
fprintf('Maximum smoothed work     : %.3f eV\n',max_work);
fprintf('Position of maximum work  : %.3f Å\n',z_max_work);
fprintf('=================================================\n\n');

%% 5. Figure settings
fontName = 'Times New Roman';
labelSize = 12;
tickSize = 11;
legendSize = 10;
axisWidth = 1.1;
lineWidth = 1.9;

c_work = '#D55E00';
c_CN = '#0072B2';
c_max = '#E69F00';

fig = figure('Color','w','Units','centimeters','Position',[2 2 18 12]);
ax = axes('Parent',fig,'Units','normalized','Position',[0.16 0.15 0.66 0.80]);
hold(ax,'on');

%% 6. Left Y-axis: accumulated pulling work
yyaxis(ax,'left');
hWork = plot(ax,Z_plot,work_plot,'-','Color',c_work,'LineWidth',lineWidth);

scatter(ax,z_max_work,max_work,60,'o','MarkerFaceColor',c_max, ...
    'MarkerEdgeColor','k','LineWidth',0.9,'HandleVisibility','off');

work_span = max(work_plot) - min(work_plot);
if work_span <= 0, work_span = 1; end

ylim(ax,[0.6 1.65]);

text(ax,z_max_work,max_work+0.04*work_span,sprintf('%.2f eV',max_work), ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName',fontName,'FontSize',9.5,'FontWeight','bold','Color','k');

ylabel(ax,'Accumulated pulling work (eV)','Interpreter','none', ...
    'FontName',fontName,'FontSize',labelSize);
ax.YAxis(1).Color = c_work;

%% 7. Right Y-axis: hydration coordination
yyaxis(ax,'right');
hCN = plot(ax,Z_plot,CN_plot,'-','Color',c_CN,'LineWidth',lineWidth);

ylabel(ax,'Coordination number, N_{H_2O}','Interpreter','tex', ...
    'FontName',fontName,'FontSize',labelSize);
ylim(ax,[2 6]);
yticks(ax,2:1:6);
ax.YAxis(2).Color = c_CN;

%% 8. Approximate Zn slab boundary
xline(ax,z_surface_abs,':','Color',[0.35 0.35 0.35], ...
    'LineWidth',1.2,'HandleVisibility','off');

%% 8-1. Direction toward Zn surface
annotation(fig,'arrow',[0.72 0.57],[0.86 0.86], ...
    'Color',[0.25 0.25 0.25], ...
    'LineStyle','-', ...
    'LineWidth',1.2, ...
    'HeadLength',7, ...
    'HeadWidth',7);

text(ax,10.7,5.68,'Toward Zn surface', ...
    'FontName',fontName, ...
    'FontSize',9, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'Color',[0.25 0.25 0.25]);

%% 9. Axes
xlabel(ax,'z-position, z (Å)','Interpreter','none', ...
    'FontName',fontName,'FontSize',labelSize);

xlim(ax,[z_view_min_abs z_view_max_abs]);
xticks(ax,8:1:12);

set(ax,'FontName',fontName,'FontSize',tickSize,'LineWidth',axisWidth, ...
    'Box','on','TickDir','in','XDir','normal', ...
    'XMinorTick','off','YMinorTick','off');

legend(ax,[hWork hCN],{'Pulling work','Coordination number'}, ...
    'Location','southeast','FontName',fontName, ...
    'FontSize',legendSize,'Box','off');

ax.Toolbar.Visible = 'off';
grid(ax,'off');
hold(ax,'off');

%% 10. Export
drawnow;
exportgraphics(fig,'save/fig14_4_3_b_smd_work_coordination.pdf','ContentType','vector');
exportgraphics(fig,'save/fig14_4_3_b_smd_work_coordination_600dpi.png','Resolution',600);

%% ========================================================================
% Local function: extract target Zn from LAMMPS dump
%% ========================================================================
function [step_out,z_out,cn_out] = extract_target_from_dump(filename,target_id)

    fid = fopen(filename,'r');
    if fid == -1, error('Cannot open dump file: %s',filename); end

    step_out = [];
    z_out = [];
    cn_out = [];
    curr_step = -1;
    in_atoms = false;

    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line), break; end

        if startsWith(line,'ITEM: TIMESTEP')
            curr_step = str2double(fgetl(fid));
            in_atoms = false;
        elseif startsWith(line,'ITEM: ATOMS')
            in_atoms = true;
        elseif startsWith(line,'ITEM:')
            in_atoms = false;
        elseif in_atoms
            vals = sscanf(line,'%f');
            if numel(vals) >= 6 && vals(1) == target_id
                step_out(end+1,1) = curr_step;
                z_out(end+1,1) = vals(5);
                cn_out(end+1,1) = vals(6);
            end
        end
    end

    fclose(fid);
end