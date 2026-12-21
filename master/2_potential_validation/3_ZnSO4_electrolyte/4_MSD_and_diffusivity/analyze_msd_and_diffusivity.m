%% Mean Squared Displacement and Self-Diffusivity - AIMD vs HDNNP
% Parses AIMD trajectories and loads HDNNP-MD results.
% Unwraps atomic coordinates under periodic boundary conditions.
% Calculates and averages species-resolved MSD across multiple trajectories.
% Estimates self-diffusion coefficients using linear regression
% and the three-dimensional Einstein relation.
%
% Diffusion coefficient: D = slope / 6
% Unit conversion: 1 Angstrom^2/ps = 1e-4 cm^2/s
% ========================================================================

clearvars -except T_NNP MSD_NNP T_AIMD MSD_AIMD;
close all; clc;

%% ===== 1. Settings =====
dt_ps = 0.001;                 % 1 fs
equil_removed_ps = 0.5;

plot_start_abs = 1.5;
plot_end_abs = 10.0;

fit_start_abs = 5.5;
fit_end_abs = 10.0;

t_end_internal = plot_end_abs-equil_removed_ps;
skipFrame_AIMD = round(equil_removed_ps/dt_ps);
maxProdFrame = round(t_end_internal/dt_ps);

so4_cutoff = 1.6;

species = ["Water O","S","Zn"];
target_species = [1,3];

%% ===== 2. File paths =====
baseAIMD = "Z:/4_SIMPLE_NN/7_final_ver_1/3_elec_bulk/0_2_msd_AIMD";
selected_seeds = 1:333;

aimdDirs = [fullfile(baseAIMD,"2_aimd"), ...
            fullfile(baseAIMD,"3_change_seed",string(selected_seeds))];

aimdDirs = aimdDirs(isfolder(aimdDirs));

baseNNP = "Z:/4_SIMPLE_NN/7_final_ver_1/3_elec_bulk/5_newnew_msd";

nnpDirs = [fullfile(baseNNP,"0_trial"), ...
           fullfile(baseNNP,"1_normal_size",string(1:400))];

nnpDirs = nnpDirs(isfolder(nnpDirs));

fprintf('========================================================\n');
fprintf('Detected trajectory folders\n');
fprintf('AIMD  : %d\n',numel(aimdDirs));
fprintf('HDNNP : %d\n',numel(nnpDirs));
fprintf('========================================================\n');

%% ===== 3. Data extraction =====
if exist('T_AIMD','var') && ~isempty(T_AIMD) && ...
   exist('MSD_AIMD','var') && ~isempty(MSD_AIMD) && ...
   exist('T_NNP','var') && ~isempty(T_NNP) && ...
   exist('MSD_NNP','var') && ~isempty(MSD_NNP)

    fprintf('\nExisting parsed data found in workspace.\n');
    fprintf('Skipping trajectory parsing.\n\n');

else

    fprintf('\nStarting trajectory parsing...\n');

    %% ===== 3-1. HDNNP =====
    threshold_time_nnp = t_end_internal-2*dt_ps;

    nnpFiles = ["msd_o_h2o.txt","msd_s.txt","msd_zn.txt"];

    T_NNP_list = cell(3,1);
    MSD_NNP_list = cell(3,1);

    fprintf('\n>> Loading HDNNP data... (%d folders)\n',numel(nnpDirs));

    for r = 1:numel(nnpDirs)

        if mod(r,50)==0 || r==1 || r==numel(nnpDirs)
            fprintf('   Progress: %3d / %3d\n',r,numel(nnpDirs));
        end

        nnp_cache_file = fullfile(nnpDirs(r),"parsed_nnp_cache.mat");

        if isfile(nnp_cache_file)

            load(nnp_cache_file,'t_data','msd_data');

        else

            t_data = cell(3,1);
            msd_data = cell(3,1);

            for i = 1:3

                fpath = fullfile(nnpDirs(r),nnpFiles(i));

                if isfile(fpath)

                    data = readmatrix(fpath,'CommentStyle','#');

                    if size(data,2)>=5
                        t_data{i} = data(:,1)*dt_ps;
                        msd_data{i} = data(:,5);
                    end

                end

            end

            if ~isempty(t_data{1})

                duration_check = t_data{1}(end)-t_data{1}(1);

                if duration_check>=threshold_time_nnp
                    save(nnp_cache_file,'t_data','msd_data');
                end

            end

        end

        if isempty(t_data{1})
            continue;
        end

        nnp_duration = t_data{1}(end)-t_data{1}(1);

        if nnp_duration<threshold_time_nnp
            continue;
        end

        for i = 1:3

            if ~isempty(t_data{i})
                T_NNP_list{i}{end+1} = t_data{i};
                MSD_NNP_list{i}{end+1} = msd_data{i};
            end

        end

    end

    T_NNP = cell(3,1);
    MSD_NNP = cell(3,1);

    for i = 1:3
        [T_NNP{i},MSD_NNP{i}] = merge_cells(T_NNP_list{i},MSD_NNP_list{i});
    end

    fprintf('   HDNNP data extraction completed.\n');

    %% ===== 3-2. AIMD =====
    aimdFields = ["waterO","S","Zn"];

    T_AIMD = {};
    MSD_AIMD = cell(3,1);

    threshold_time_aimd = t_end_internal-0.01;

    fprintf('\n>> Parsing AIMD XDATCAR files... (%d folders)\n',numel(aimdDirs));

    for r = 1:numel(aimdDirs)

        if mod(r,10)==0 || r==1 || r==numel(aimdDirs)
            fprintf('   Progress: %3d / %3d\n',r,numel(aimdDirs));
        end

        cache_file = fullfile(aimdDirs(r),"parsed_msd_cache.mat");

        if isfile(cache_file)

            load(cache_file,'t_ps','msdData');

        else

            xdatcar = fullfile(aimdDirs(r),"XDATCAR");

            if ~isfile(xdatcar)
                continue;
            end

            [t_ps,msdData] = parse_xdatcar(xdatcar,dt_ps, ...
                skipFrame_AIMD,maxProdFrame,so4_cutoff);

            if ~isempty(t_ps) && t_ps(end)>=threshold_time_aimd
                save(cache_file,'t_ps','msdData');
            end

        end

        if isempty(t_ps) || t_ps(end)<threshold_time_aimd
            continue;
        end

        T_AIMD{end+1} = t_ps;

        for i = 1:3
            MSD_AIMD{i}{end+1} = msdData.(aimdFields(i));
        end

    end

    fprintf('   AIMD data extraction completed.\n');

end

%% ===== 4. Number of trajectories =====
fprintf('\n========================================================\n');
fprintf('Loaded trajectories\n');
fprintf('AIMD  Water O : %d\n',numel(MSD_AIMD{1}));
fprintf('AIMD  Zn      : %d\n',numel(MSD_AIMD{3}));
fprintf('HDNNP Water O : %d\n',size(MSD_NNP{1},2));
fprintf('HDNNP Zn      : %d\n',size(MSD_NNP{3},2));
fprintf('========================================================\n');

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';

labelSize = 13;
tickSize = 11;
legendSize = 10;

axisWidth = 1.2;

lw_AIMD = 1.8;
lw_HDNNP = 2.0;
lw_fit = 1.2;

c_WaterO = '#0072B2';
c_Zn = '#E69F00';

plot_colors = {c_WaterO,'',c_Zn};

fig = figure('Color','w','Units','centimeters','Position',[2 2 24 12]);
ax = axes('Parent',fig,'Units','normalized','Position',[0.11 0.15 0.85 0.80]);
hold(ax,'on');

D_AIMD = nan(3,1);
D_HDNNP = nan(3,1);

R2_AIMD = nan(3,1);
R2_HDNNP = nan(3,1);

%% ===== 6. MSD and diffusion analysis =====
for i = target_species

    %% ----- 6-1. AIMD -----
    [t_aimd_internal,M_aimd] = merge_cells(T_AIMD,MSD_AIMD{i});

    if ~isempty(M_aimd)

        mask_available = t_aimd_internal<=t_end_internal;
        t_aimd_internal = t_aimd_internal(mask_available);
        M_aimd = M_aimd(mask_available,:);

        % Ensemble-averaged MSD
        msd_aimd = mean(M_aimd,2,'omitnan');
        msd_aimd = msd_aimd-msd_aimd(1);

        % Convert to actual simulation time
        t_aimd_abs = t_aimd_internal+equil_removed_ps;

        % Display actual simulation time: 1.5 - 10.0 ps
        mask_plot = (t_aimd_abs>=plot_start_abs) & ...
                    (t_aimd_abs<=plot_end_abs);

        t_plot_abs = t_aimd_abs(mask_plot);
        msd_plot = msd_aimd(mask_plot);

        % Vertical shift: MSD(1.5 ps) = 0
        msd_reference = msd_plot(1);
        msd_plot_shifted = msd_plot-msd_reference;

        % Plot AIMD MSD
        plot(ax,t_plot_abs,msd_plot_shifted,'--', ...
            'LineWidth',lw_AIMD, ...
            'Color',plot_colors{i}, ...
            'DisplayName',sprintf('%s (AIMD)',species(i)));

        % Linear regression: actual simulation time 5.5 - 10.0 ps
        mask_fit = (t_aimd_abs>=fit_start_abs) & ...
                   (t_aimd_abs<=fit_end_abs);

        t_fit_abs = t_aimd_abs(mask_fit);
        msd_fit = msd_aimd(mask_fit)-msd_reference;

        if numel(t_fit_abs)>1

            p = polyfit(t_fit_abs,msd_fit,1);
            yfit = polyval(p,t_fit_abs);

            SSres = sum((msd_fit-yfit).^2);
            SStot = sum((msd_fit-mean(msd_fit)).^2);

            if SStot>0
                R2_AIMD(i) = 1-SSres/SStot;
            end

            % 3D Einstein relation
            D_AIMD(i) = (p(1)/6)*1e-4;

            % Black dashed fitting line
            plot(ax,t_fit_abs,yfit,'k--', ...
                'LineWidth',lw_fit, ...
                'HandleVisibility','off');

        end

    end

    %% ----- 6-2. HDNNP -----
    if ~isempty(MSD_NNP{i})

        t_nnp_internal = T_NNP{i}-T_NNP{i}(1);

        mask_available = t_nnp_internal<=t_end_internal;
        t_nnp_internal = t_nnp_internal(mask_available);

        % Ensemble-averaged MSD
        msd_nnp = mean(MSD_NNP{i}(mask_available,:),2,'omitnan');
        msd_nnp = msd_nnp-msd_nnp(1);

        % Convert to actual simulation time
        t_nnp_abs = t_nnp_internal+equil_removed_ps;

        % Display actual simulation time: 1.5 - 10.0 ps
        mask_plot = (t_nnp_abs>=plot_start_abs) & ...
                    (t_nnp_abs<=plot_end_abs);

        t_plot_abs = t_nnp_abs(mask_plot);
        msd_plot = msd_nnp(mask_plot);

        % Vertical shift: MSD(1.5 ps) = 0
        msd_reference = msd_plot(1);
        msd_plot_shifted = msd_plot-msd_reference;

        % Plot HDNNP MSD
        plot(ax,t_plot_abs,msd_plot_shifted,'-', ...
            'LineWidth',lw_HDNNP, ...
            'Color',plot_colors{i}, ...
            'DisplayName',sprintf('%s (HDNNP)',species(i)));

        % Linear regression: actual simulation time 5.5 - 10.0 ps
        mask_fit = (t_nnp_abs>=fit_start_abs) & ...
                   (t_nnp_abs<=fit_end_abs);

        t_fit_abs = t_nnp_abs(mask_fit);
        msd_fit = msd_nnp(mask_fit)-msd_reference;

        if numel(t_fit_abs)>1

            p = polyfit(t_fit_abs,msd_fit,1);
            yfit = polyval(p,t_fit_abs);

            SSres = sum((msd_fit-yfit).^2);
            SStot = sum((msd_fit-mean(msd_fit)).^2);

            if SStot>0
                R2_HDNNP(i) = 1-SSres/SStot;
            end

            % 3D Einstein relation
            D_HDNNP(i) = (p(1)/6)*1e-4;

            % Black solid fitting line
            plot(ax,t_fit_abs,yfit,'k-', ...
                'LineWidth',lw_fit, ...
                'HandleVisibility','off');

        end

    end

end

%% ===== 7. Figure formatting =====
xlabel(ax,'Simulation time, t (ps)', ...
    'Interpreter','none', ...
    'FontSize',labelSize, ...
    'FontName',fontName);

ylabel(ax,'Shifted MSD (Å²)', ...
    'Interpreter','none', ...
    'FontSize',labelSize, ...
    'FontName',fontName);

xlim(ax,[plot_start_abs plot_end_abs]);
ylim(ax,[0 1.0]);

xticks(ax,2:1:10);

set(ax, ...
    'FontSize',tickSize, ...
    'FontName',fontName, ...
    'LineWidth',axisWidth, ...
    'Box','on', ...
    'TickDir','in', ...
    'XMinorTick','off', ...
    'YMinorTick','off');

legend(ax, ...
    'Location','northwest', ...
    'FontSize',legendSize, ...
    'FontName',fontName, ...
    'NumColumns',2, ...
    'Box','off');

ax.Toolbar.Visible = 'off';
grid(ax,'off');

hold(ax,'off');

%% ===== 8. Final diffusion results =====
fprintf('\n===============================================================\n');
fprintf('FINAL DIFFUSION COEFFICIENTS\n');
fprintf('Actual fitting interval = %.1f - %.1f ps\n', ...
    fit_start_abs,fit_end_abs);

fprintf('Displayed fitting interval = %.1f - %.1f ps\n', ...
    fit_start_abs,fit_end_abs);

fprintf('===============================================================\n');

fprintf('%-12s | %-27s | %-27s\n', ...
    'Species','AIMD D [cm^2/s] (R^2)','HDNNP D [cm^2/s] (R^2)');

fprintf('---------------------------------------------------------------\n');

for i = target_species
    fprintf('%-12s | %.4e (%.5f)        | %.4e (%.5f)\n', ...
        species(i),D_AIMD(i),R2_AIMD(i),D_HDNNP(i),R2_HDNNP(i));
end

fprintf('===============================================================\n');

%% ===== 9. Export =====
%drawnow;

%exportgraphics(fig,'save/fig10_4_2_2_2_c_msd_diffusion.pdf','ContentType','vector');
%exportgraphics(fig,'save/fig10_4_2_2_2_c_msd_diffusion_600dpi.png','Resolution',600);

%% ========================================================================
% Local Functions
%% ========================================================================

function [t,M] = merge_cells(tList,msdList)

    if isempty(msdList)
        t = [];
        M = [];
        return;
    end

    maxL = max(cellfun(@numel,msdList));
    M = nan(maxL,numel(msdList));

    for i = 1:numel(msdList)
        M(1:numel(msdList{i}),i) = msdList{i};
    end

    [~,maxIdx] = max(cellfun(@numel,tList));
    t = tList{maxIdx};

end

function [t_ps,msdData] = parse_xdatcar(xdatcar,dt,skip,maxProd,cut)

    lines = readlines(xdatcar);

    scale = str2double(lines(2));
    lat = reshape(sscanf(join(lines(3:5)),'%f'),3,3)'*scale;

    elems = string(split(strtrim(lines(6))))';
    nums = sscanf(lines(7),'%d')';
    nAt = sum(nums);

    cfg = find(contains(lines,"configuration","IgnoreCase",true));

    nFrames = min(numel(cfg)-skip,maxProd);
    frames = zeros(nAt,3,nFrames);

    for f = 1:nFrames

        idx = cfg(skip+f)+1;

        frames(:,:,f) = reshape( ...
            sscanf(join(lines(idx:idx+nAt-1)),'%f'),3,nAt)';

    end

    t_ps = (0:nFrames-1)'*dt;

    idxH = [];
    idxO = [];
    idxS = [];
    idxZn = [];
    curr = 1;

    for i = 1:numel(elems)

        idx = curr:curr+nums(i)-1;
        curr = curr+nums(i);

        switch lower(elems(i))

            case "h"
                idxH = idx;

            case "o"
                idxO = idx;

            case "s"
                idxS = idx;

            case "zn"
                idxZn = idx;

        end

    end

    idxSO4O = [];
    frac0 = frames(:,:,1);

    for o = idxO

        dr = frac0(o,:)-frac0(idxS,:);
        dr = (dr-round(dr))*lat;

        if any(vecnorm(dr,2,2)<=cut)
            idxSO4O(end+1) = o;
        end

    end

    idxWaterO = setdiff(idxO,idxSO4O);

    msdData.waterO = calc_msd(frames(idxWaterO,:,:),lat);
    msdData.S = calc_msd(frames(idxS,:,:),lat);
    msdData.Zn = calc_msd(frames(idxZn,:,:),lat);

end

function msd = calc_msd(frac,lat)

    if isempty(frac)
        msd = nan(size(frac,3),1);
        return;
    end

    df = diff(frac,1,3);
    df = df-round(df);

    frac_un = cat(3,frac(:,:,1),frac(:,:,1)+cumsum(df,3));

    dr = zeros(size(frac_un));

    for f = 1:size(frac,3)
        dr(:,:,f) = (frac_un(:,:,f)-frac_un(:,:,1))*lat;
    end

    msd = squeeze(mean(sum(dr.^2,2),1));

end