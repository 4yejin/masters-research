%% Interfacial Water Mass Density - AIMD vs HDNNP
% Calculates water density profiles along the z-direction
% at the Zn(0001)/H2O interface.
% Processes AIMD trajectories and HDNNP-MD density data.
% Converts hydrogen and oxygen number densities to mass density.
% Averages density profiles across multiple trajectories.

clear; clc; close all;

%% ===== 1. Settings =====
mass_H = 1.008;
mass_O = 15.999;
conv_factor = 1.660539;

num_bins = 300;
smooth_window = 5;

% HDNNP
nnp_base_dir = "Z:/4_SIMPLE_NN/7_final_ver_1/4_interface_zn_elec/4_new_density_profile/7_develop_to5/3_5_annealing_1000/";
nnp_Lz = 29.0;
nnp_include_main = true;
nnp_seeds = [1:28,35,36];

% AIMD
aimd_target_dir = "Z:/4_SIMPLE_NN/7_final_ver_1/4_interface_zn_elec/4_new_density_profile/8_dft_vs7/2_1000K/";
aimd_seeds = [1:8,11,12];
aimd_skipFrame = 100;

%% ===== 2. HDNNP data loading =====
disp('========================================================');
disp('HDNNP Density Profile Processing');

files_H = strings(0);
files_O = strings(0);

% Main trajectory
if nnp_include_main
    fH_main = nnp_base_dir + "density_h_aimd_match.txt";
    fO_main = nnp_base_dir + "density_o_aimd_match.txt";

    if isfile(fH_main) && isfile(fO_main)
        files_H(end+1) = fH_main;
        files_O(end+1) = fO_main;
    else
        warning('HDNNP main density files not found.');
    end
end

% Selected seeds
for i = 1:length(nnp_seeds)
    curr = nnp_seeds(i);

    fH_seed = nnp_base_dir + "2_seed/" + num2str(curr) + "/density_h_aimd_match.txt";
    fO_seed = nnp_base_dir + "2_seed/" + num2str(curr) + "/density_o_aimd_match.txt";

    if isfile(fH_seed) && isfile(fO_seed)
        files_H(end+1) = fH_seed;
        files_O(end+1) = fO_seed;
    else
        warning('HDNNP seed %d excluded.',curr);
    end
end

nFiles_NNP = length(files_H);

if nFiles_NNP == 0
    error('No valid HDNNP density files.');
end

fprintf('HDNNP trajectories: %d\n',nFiles_NNP);

%% ===== 3. HDNNP density calculation =====
z_nnp = linspace(0,nnp_Lz,num_bins)';

all_H = zeros(num_bins,nFiles_NNP);
all_O = zeros(num_bins,nFiles_NNP);

for i = 1:nFiles_NNP
    data_H = readmatrix(files_H(i));
    data_O = readmatrix(files_O(i));

    data_H = data_H(~isnan(data_H(:,4)),:);
    data_O = data_O(~isnan(data_O(:,4)),:);

    chunk_ids = unique(data_H(:,1));

    z_tmp = zeros(length(chunk_ids),1);
    num_H = zeros(length(chunk_ids),1);
    num_O = zeros(length(chunk_ids),1);

    for j = 1:length(chunk_ids)
        idx_H = data_H(:,1)==chunk_ids(j);
        idx_O = data_O(:,1)==chunk_ids(j);

        num_H(j) = mean(data_H(idx_H,4));
        num_O(j) = mean(data_O(idx_O,4));

        z_tmp(j) = data_H(find(idx_H,1),2)*nnp_Lz;
    end

    all_H(:,i) = smoothdata( ...
        interp1(z_tmp,num_H,z_nnp,'linear',0), ...
        'gaussian',smooth_window);

    all_O(:,i) = smoothdata( ...
        interp1(z_tmp,num_O,z_nnp,'linear',0), ...
        'gaussian',smooth_window);
end

mean_H_nnp = mean(all_H,2);
mean_O_nnp = mean(all_O,2);

% Water mass density (g/cm^3)
mass_Tot_nnp = (mean_H_nnp*mass_H + mean_O_nnp*mass_O)*conv_factor;

%% ===== 4. AIMD data loading =====
disp('========================================================');
disp('AIMD Density Profile Processing');

valid_count = 0;
all_den_H = [];
all_den_O = [];

z_aimd = [];
aimd_Lz = 0;

for i = 1:length(aimd_seeds)
    curr = aimd_seeds(i);

    xdatcar_file = aimd_target_dir + num2str(curr) + "/XDATCAR";
    cache_file = aimd_target_dir + num2str(curr) + sprintf("/parsed_density_skip%d.mat",aimd_skipFrame);

    if isfile(cache_file)
        load(cache_file,'num_den_H','num_den_O','saved_Lz','saved_z_grid');

        if isempty(z_aimd)
            aimd_Lz = saved_Lz;
            z_aimd = saved_z_grid;
        end

        valid_count = valid_count+1;

        all_den_H(:,valid_count) = num_den_H;
        all_den_O(:,valid_count) = num_den_O;

        fprintf('AIMD seed %d: cache loaded\n',curr);
        continue;
    end

    if ~isfile(xdatcar_file)
        continue;
    end

    [lattice,elems,nums,frac_coords,~] = read_xdatcar_fast(xdatcar_file,aimd_skipFrame);

    Lz = lattice(3,3);
    Area = abs(dot(lattice(1,:),cross(lattice(2,:),lattice(3,:))))/Lz;

    z_edges = linspace(0,Lz,num_bins+1);
    dz = Lz/num_bins;

    if isempty(z_aimd)
        aimd_Lz = Lz;
        z_aimd = (z_edges(1:end-1)+dz/2)';
    end

    idxH = [];
    idxO = [];
    c_idx = 1;

    for j = 1:numel(elems)
        idx = c_idx:c_idx+nums(j)-1;
        c_idx = c_idx+nums(j);

        if strcmpi(elems(j),'H'), idxH = idx; end
        if strcmpi(elems(j),'O'), idxO = idx; end
    end

    nFrames = size(frac_coords,3);
    Vol_bin = Area*dz;

    num_den_H = histcounts( ...
        mod(reshape(frac_coords(idxH,3,:),[],1)*Lz,Lz), ...
        z_edges)'/(nFrames*Vol_bin);

    num_den_O = histcounts( ...
        mod(reshape(frac_coords(idxO,3,:),[],1)*Lz,Lz), ...
        z_edges)'/(nFrames*Vol_bin);

    saved_Lz = Lz;
    saved_z_grid = z_aimd;

    save(cache_file,'num_den_H','num_den_O','saved_Lz','saved_z_grid');

    valid_count = valid_count+1;

    all_den_H(:,valid_count) = num_den_H;
    all_den_O(:,valid_count) = num_den_O;
end

if valid_count == 0
    error('No valid AIMD density data.');
end

mass_Tot_aimd = ( ...
    smoothdata(mean(all_den_H,2),'gaussian',smooth_window)*mass_H + ...
    smoothdata(mean(all_den_O,2),'gaussian',smooth_window)*mass_O) ...
    *conv_factor;

fprintf('AIMD trajectories: %d\n',valid_count);

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';

labelSize = 13;
tickSize = 11;
panelSize = 13;
legendSize = 10;

axisWidth = 1.2;
lw_AIMD = 1.8;
lw_HDNNP = 2.0;

c_AIMD = 'k';
c_HDNNP = '#D55E00';

fig = figure('Color','w','Units','centimeters','Position',[2 2 24 12.0]);

ax = axes('Parent',fig,'Units','normalized','Position',[0.10 0.15 0.86 0.79]);
hold(ax,'on');

%% ===== 6. Density profile plot =====

% AIMD: black dashed
plot(ax,z_aimd,mass_Tot_aimd,'--', ...
    'Color',c_AIMD, ...
    'LineWidth',lw_AIMD, ...
    'DisplayName','AIMD');

% HDNNP: orange solid
plot(ax,z_nnp,mass_Tot_nnp,'-', ...
    'Color',c_HDNNP, ...
    'LineWidth',lw_HDNNP, ...
    'DisplayName','HDNNP');

%% ===== 7. Axis formatting =====

xlabel(ax,'Position, z (Å)', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

ylabel(ax,'Water mass density (g/cm³)', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

xlim(ax,[5 min(nnp_Lz,aimd_Lz)]);

max_y = max([max(mass_Tot_nnp),max(mass_Tot_aimd)]);
ylim(ax,[0 max_y*1.15]);

xticks(ax,5:5:30);

set(ax, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'Box','on', ...
    'TickDir','in', ...
    'XMinorTick','off', ...
    'YMinorTick','off');

legend(ax, ...
    'Location','northwest', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Box','off');

text(ax,-0.06,1.04,'(a)', ...
    'Units','normalized', ...
    'FontName',fontName, ...
    'FontSize',panelSize, ...
    'FontWeight','bold', ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','top', ...
    'Interpreter','none', ...
    'Clipping','off');

ax.Toolbar.Visible = 'off';
grid(ax,'off');
hold(ax,'off');

%% ===== 8. Export =====
drawnow;

exportgraphics(fig,'save/fig11_4_2_3_a_interfacial_water_density.pdf','ContentType','vector');
exportgraphics(fig,'save/fig11_4_2_3_a_interfacial_water_density_600dpi.png','Resolution',600);

%% ========================================================================
% Local function: VASP XDATCAR parser
%% ========================================================================

function [lattice,elems,nums,frames,nFrameTotal] = read_xdatcar_fast(filename,skipFrame)

    lines = readlines(filename);

    scale = str2double(strtrim(lines(2)));

    lattice = zeros(3,3);

    for i = 1:3
        lattice(i,:) = sscanf(char(lines(2+i)),'%f %f %f')';
    end

    lattice = lattice*scale;

    elems = string(split(strtrim(lines(6))))';
    nums = sscanf(char(lines(7)),'%d')';
    nAtoms = sum(nums);

    configLines = find(contains(lines,"configuration","IgnoreCase",true));
    nFrameTotal = numel(configLines);

    if nFrameTotal<=skipFrame
        error('Insufficient AIMD frames.');
    end

    selectedFrames = (skipFrame+1):nFrameTotal;
    nFrame = numel(selectedFrames);

    frames = zeros(nAtoms,3,nFrame);

    for ff = 1:nFrame
        startLine = configLines(selectedFrames(ff))+1;

        coords = sscanf( ...
            join(lines(startLine:startLine+nAtoms-1)),'%f');

        frames(:,:,ff) = reshape(coords,3,nAtoms)';
    end
end