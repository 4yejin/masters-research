%figure 4.7.
% Figure 8 - Continuous Hydrogen-Bond Correlation Functions
clear; clc; close all;

%% ===== 1. Settings =====
T_list = [300 325 350 375 400 425 450];
nT = numel(T_list);
MAX_SEEDS = 100;

use_time_cutoff = true;
max_time_ps = 4.0;
fit_tmin = 0.10;

base_NNP = "Z:/4_SIMPLE_NN/7_final_ver_1/1_H2O/2_ACF__restart/2_12343_seed/";
base_AIMD = "Z:/4_SIMPLE_NN/7_final_ver_1/1_H2O/0_2_ACF_AIMD/";

files_NNP = strings(MAX_SEEDS,nT);
files_AIMD = strings(MAX_SEEDS,nT);

%% ===== 2. Scan HDNNP files =====
for iT = 1:nT
    folder_prefix = sprintf('%d_%d',iT,T_list(iT));

    f_orig = base_NNP + folder_prefix + "/fortran/finaldata_acf_fortran";
    if isfile(f_orig), files_NNP(1,iT) = f_orig; end

    for seed_idx = 1:MAX_SEEDS-1
        f_seed = base_NNP + folder_prefix + sprintf("/%d/fortran/finaldata_acf_fortran",seed_idx);
        if ~isfile(f_seed), break; end
        files_NNP(seed_idx+1,iT) = f_seed;
    end
end

%% ===== 3. Scan AIMD files =====
for iT = 1:nT
    folder_prefix = sprintf('%d_%d',iT,T_list(iT));

    f_orig = base_AIMD + folder_prefix + "/finaldata_acf_fortran";
    if isfile(f_orig), files_AIMD(1,iT) = f_orig; end

    for seed_idx = 1:MAX_SEEDS-1
        f_seed = base_AIMD + folder_prefix + sprintf("/%d/finaldata_acf_fortran",seed_idx);
        if ~isfile(f_seed), break; end
        files_AIMD(seed_idx+1,iT) = f_seed;
    end
end

%% ===== 4. Ensemble processing =====
disp('===== AIMD Data Processing =====');
AIMD_data = process_ensemble_full(files_AIMD,T_list,MAX_SEEDS,nT,fit_tmin,use_time_cutoff,max_time_ps);

disp('===== HDNNP Data Processing =====');
NNP_data = process_ensemble_full(files_NNP,T_list,MAX_SEEDS,nT,fit_tmin,use_time_cutoff,max_time_ps);

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';
labelSize = 13;
tickSize = 11;
panelSize = 13;
legendSize = 10;
axisWidth = 1.2;
lineWidth = 1.8;

% Temperature-dependent colors: light blue -> dark red
cmap = [
    146 197 222   % 300 K
    100 165 205   % 325 K
     70 140 180   % 350 K
    110 120 140   % 375 K
    150  95 105   % 400 K
    155  60  70   % 425 K
    125  20  35   % 450 K
] / 255;

panelLabels = {'(a)','(b)'};
dataSets = {AIMD_data,NNP_data};

fig = figure('Color','w','Units','centimeters','Position',[2 2 24 10.0]);

ax(1) = axes('Parent',fig,'Units','normalized','Position',[0.09 0.18 0.38 0.74]);
ax(2) = axes('Parent',fig,'Units','normalized','Position',[0.57 0.19 0.38 0.74]);

%% ===== 6. Continuous HB ACF =====
for k = 1:2
    axk = ax(k);
    hold(axk,'on');

    hTemp = gobjects(nT,1);

    for iT = 1:nT
        d = dataSets{k}(iT);
        assert(~isempty(d.t_mean) && ~isempty(d.Cc_mean), ...
            'Missing ACF data: panel %d, temperature %d K.',k,T_list(iT));

        hTemp(iT) = plot(axk,d.t_mean,d.Cc_mean,'-', ...
            'Color',cmap(iT,:),'LineWidth',lineWidth);
    end

    xlabel(axk,'Time (ps)','FontName',fontName,'FontSize',labelSize,'Interpreter','none');
    ylabel(axk,'$S_{\mathrm{HB}}(\tau)$','Interpreter','latex','FontSize',labelSize);

    xlim(axk,[0 4]);
    ylim(axk,[0 1.05]);
    xticks(axk,0:1:4);
    yticks(axk,0:0.2:1.0);

    set(axk,'FontName',fontName,'FontSize',tickSize,'LineWidth',axisWidth, ...
        'TickDir','in','Box','on','XMinorTick','off','YMinorTick','off');

    text(axk,-0.15,1.02,panelLabels{k},'Units','normalized', ...
        'FontName',fontName,'FontSize',panelSize,'FontWeight','bold', ...
        'HorizontalAlignment','left','VerticalAlignment','top', ...
        'Interpreter','none','Clipping','off');

    if k == 1
        lgd = legend(axk,hTemp,compose('%d K',T_list), ...
            'Location','northeast', ...
            'FontName',fontName, ...
            'FontSize',legendSize, ...
            'Box','off');
        drawnow;
        lgd.Position(1) = lgd.Position(1) + 0.01;
        lgd.Position(2) = lgd.Position(2) + 0.01;
    end

    axk.Toolbar.Visible = 'off';
    grid(axk,'off');
end

%% ===== 7. Export =====
drawnow;

exportgraphics(fig,'save/fig8_4_2_2_2_a_hb_correlation.pdf','ContentType','vector');
exportgraphics(fig,'save/fig8_4_2_2_2_a_hb_correlation_600dpi.png','Resolution',600);

%% =========================================================
% Local Functions
%% =========================================================

function data_struct = process_ensemble_full(files_array,T_list,nSeeds,nT,fit_tmin,use_cutoff,max_t)

    data_struct = struct('T',cell(nT,1),'t_mean',[],'Cc_mean',[]);

    for iT = 1:nT
        data_struct(iT).T = T_list(iT);

        all_t = [];
        all_Cc = [];
        cc_vals = [];
        valid_seeds = 0;

        for iS = 1:nSeeds
            fname = files_array(iS,iT);
            if fname == "" || ~isfile(fname), continue; end

            [t,Cc] = load_acf_file(fname,use_cutoff,max_t);
            if isempty(t), continue; end

            valid_seeds = valid_seeds+1;

            fit_cc = fit_kww_fixedA(t,Cc,fit_tmin);
            if fit_cc.success
                cc_vals(end+1) = fit_cc.mean_ps;
            end

            if isempty(all_t)
                all_t = t;
                all_Cc = Cc;
            else
                Cc_interp = interp1(t,Cc,all_t,'linear','extrap');
                all_Cc = [all_Cc,Cc_interp];
            end
        end

        fprintf('%d K: %d trajectories merged\n',T_list(iT),valid_seeds);

        if ~isempty(cc_vals)
            data_struct(iT).t_mean = all_t;
            data_struct(iT).Cc_mean = mean(all_Cc,2);
        end
    end
end

function [t,Cc] = load_acf_file(filename,use_cutoff,max_t)

    opts = detectImportOptions(filename,'FileType','text');
    opts.DataLines = [2 Inf];
    raw = readmatrix(filename,opts);

    if isempty(raw) || size(raw,1)<5
        t=[]; Cc=[]; return;
    end

    assert(size(raw,2)>=3,'ACF file must contain at least 3 columns.');

    raw = raw(:,1:3);
    raw = raw(all(isfinite(raw),2),:);
    raw = sortrows(raw,1);

    if use_cutoff
        raw = raw(raw(:,1)<=max_t,:);
    end

    t = raw(:,1);
    Cc = raw(:,3);
end

function fitout = fit_kww_fixedA(t,yraw,fit_tmin)

    fitout = struct('mean_ps',NaN,'success',false);

    mask = isfinite(t) & isfinite(yraw) & (t>=fit_tmin) & (yraw>0);
    if nnz(mask)<8, return; end

    x = t(mask);
    y = yraw(mask);

    tau0 = max(trapz(t,max(yraw,0)),0.5);
    beta0 = 0.7;
    q0 = [log(tau0),log(beta0/(1-beta0))];

    model_q = @(q,x) exp(-(x./exp(q(1))).^(1./(1+exp(-q(2)))));
    obj = @(q) sum((y-model_q(q,x)).^2);

    options = optimset('Display','off','TolX',1e-8,'TolFun',1e-10,'MaxFunEvals',1e5,'MaxIter',1e4);

    [qbest,~,exitflag] = fminsearch(obj,q0,options);

    tau_fit = exp(qbest(1));
    beta_fit = 1/(1+exp(-qbest(2)));
    yfit = exp(-(t./tau_fit).^beta_fit);

    SSR = sum((y-yfit(mask)).^2);
    SST = sum((y-mean(y)).^2);

    if SST>0
        R2 = 1-SSR/SST;
    else
        R2 = NaN;
    end

    mean_tau = (tau_fit/beta_fit)*gamma(1/beta_fit);

    ok = isfinite(tau_fit) && isfinite(beta_fit) && isfinite(mean_tau) && ...
         tau_fit>0 && beta_fit>0 && beta_fit<1 && isfinite(R2);

    fitout.mean_ps = mean_tau;
    fitout.success = ok && exitflag>0;
end