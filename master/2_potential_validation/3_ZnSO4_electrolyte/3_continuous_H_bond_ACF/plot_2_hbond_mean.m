%figure 4.8.
%% =========================================================
%  Figure 9 - Hydrogen-bond lifetime and Arrhenius analysis
%  목적:
%   (a) Mean H-bond lifetime vs temperature with SEM
%   (b) Arrhenius plot with linear fits
%
%  특징:
%   - [중요] 단순 표준편차(SD)가 아닌 표준오차(SEM)를 계산하여 통계적 유의성 확보
%   - 여러 Seed(폴더)에서 추출된 데이터를 통합하여 앙상블 평균 도출
%   - 데이터 병합 시 보간법(interp1) 적용으로 서로 다른 시뮬레이션 길이 충돌 완벽 방지
%% =========================================================
clear; clc; close all;

%% =========================
% 1. 사용자 설정 및 파일 경로 입력
% ==========================
% (1) 분석 파라미터 설정
use_time_cutoff = true; % true: 뒷부분의 노이즈가 심한 데이터를 잘라냄 / false: 전체 사용
max_time_ps     = 4.0;  % 자를 기준 시간 (ps). 보통 4ps 정도면 수소결합 붕괴를 보기에 충분함.
fit_tmin        = 0.10; % 피팅(Fitting) 시작 시간 (ps). 아주 극초반(0.1ps 이하)의 Libration(제자리 흔들림) 구간은 지수 함수 피팅에서 제외하기 위함.

% (2) 시스템 설정
T_list = [300, 325, 350, 375, 400, 425, 450]; % 시뮬레이션 온도 리스트
nT = length(T_list); % 온도의 총 개수 (7개)
MAX_SEEDS = 100;

files_NNP  = strings(MAX_SEEDS, nT);
files_AIMD = strings(MAX_SEEDS, nT);
base_NNP  = "Z:/4_SIMPLE_NN/7_final_ver_1/1_H2O/2_ACF__restart/2_12343_seed/";
base_AIMD = "Z:/4_SIMPLE_NN/7_final_ver_1/1_H2O/0_2_ACF_AIMD/";

% (1) NNP 파일 자동 스캔
for iT = 1:nT
    folder_prefix = sprintf('%d_%d', iT, T_list(iT));
    
    % 오리지널 폴더(1번 역할) 탐색
    f_orig = base_NNP + folder_prefix + "/fortran/finaldata_acf_fortran";
    if exist(char(f_orig), 'file'), files_NNP(1, iT) = f_orig; end
    
    % 추가 Seed 폴더 (1, 2, 3...) 자동 탐색 (없을 때까지 무한 반복)
    seed_idx = 1;
    while true
        f_seed = base_NNP + folder_prefix + sprintf("/%d/fortran/finaldata_acf_fortran", seed_idx);
        if exist(char(f_seed), 'file')
            files_NNP(seed_idx + 1, iT) = f_seed; % 2번째 방부터 차곡차곡 저장
            seed_idx = seed_idx + 1;
        else
            break; % 파일이 끊기면 탐색 종료 후 다음 온도로 이동
        end
    end
end

% (2) AIMD 파일 자동 스캔
for iT = 1:nT
    folder_prefix = sprintf('%d_%d', iT, T_list(iT));
    
    % 오리지널 폴더(1번 역할) 탐색
    f_orig = base_AIMD + folder_prefix + "/finaldata_acf_fortran";
    if exist(char(f_orig), 'file'), files_AIMD(1, iT) = f_orig; end
    
    % 추가 Seed 폴더 (1, 2, 3...) 자동 탐색
    seed_idx = 1;
    while true
        f_seed = base_AIMD + folder_prefix + sprintf("/%d/finaldata_acf_fortran", seed_idx);
        if exist(char(f_seed), 'file')
            files_AIMD(seed_idx + 1, iT) = f_seed;
            seed_idx = seed_idx + 1;
        else
            break; 
        end
    end
end

%% =========================
% 3. 앙상블 데이터 처리 및 KWW 피팅
% =========================
disp('========================================================');
disp('   [NNP Data Scan & Processing]');
[NNP_data, NNP_mean, NNP_err] = process_ensemble_full(files_NNP, T_list, MAX_SEEDS, nT, fit_tmin, use_time_cutoff, max_time_ps);

disp('--------------------------------------------------------');
disp('   [AIMD Data Scan & Processing]');
[AIMD_data, AIMD_mean, AIMD_err] = process_ensemble_full(files_AIMD, T_list, MAX_SEEDS, nT, fit_tmin, use_time_cutoff, max_time_ps);
disp('========================================================');

%% =========================
% 4. Summary Table 출력
% =========================
disp(' ');
disp('================ AIMD vs NNP Lifetime (Cc KWW Mean ± SEM) ================');
fprintf('%-6s | %-15s | %-15s\n', 'T(K)', 'AIMD tau (ps)', 'NNP tau (ps)');
fprintf('%s\n', repmat('-', 1, 45));
for iT = 1:nT
    fprintf('%-6d | %6.3f ± %5.3f | %6.3f ± %5.3f\n', ...
        T_list(iT), AIMD_mean(iT), AIMD_err(iT), NNP_mean(iT), NNP_err(iT));
end

%% ===== Figure 9: Lifetime and Arrhenius =====
Ea_Tmin = 300; Ea_Tmax = 450;
mask_Ea = (T_list >= Ea_Tmin) & (T_list <= Ea_Tmax);
T_Ea = T_list(mask_Ea)';
invT_data = 1000 ./ T_Ea;

tau_AIMD = AIMD_mean(mask_Ea);
tau_NNP  = NNP_mean(mask_Ea);
sem_AIMD = AIMD_err(mask_Ea);
sem_NNP  = NNP_err(mask_Ea);

[Ea_AIMD, p_AIMD, R2_AIMD, invT_line, ~] = fit_arrhenius_lifetime(T_Ea,tau_AIMD);
[Ea_NNP, p_NNP, R2_NNP, ~, ~] = fit_arrhenius_lifetime(T_Ea,tau_NNP);

% Mean lifetime has units ps; take log of the dimensionless ratio to 1 ps
lnTau_AIMD = log(tau_AIMD);
lnTau_NNP  = log(tau_NNP);

% Convert lifetime SEM to asymmetric log-space error bars
lower_AIMD = max(tau_AIMD-sem_AIMD,eps);
upper_AIMD = tau_AIMD+sem_AIMD;
lower_NNP  = max(tau_NNP-sem_NNP,eps);
upper_NNP  = tau_NNP+sem_NNP;

err_AIMD_low  = lnTau_AIMD-log(lower_AIMD);
err_AIMD_high = log(upper_AIMD)-lnTau_AIMD;
err_NNP_low   = lnTau_NNP-log(lower_NNP);
err_NNP_high  = log(upper_NNP)-lnTau_NNP;

lnTau_fit_AIMD = polyval(p_AIMD,invT_line);
lnTau_fit_NNP  = polyval(p_NNP,invT_line);

%% ===== Figure appearance =====
fontName = 'Times New Roman';
labelSize = 13;
tickSize = 11;
panelSize = 13;
legendSize = 11;
axisWidth = 1.2;

c_AIMD = 'k';
c_NNP = '#D55E00';

fig = figure('Color','w','Units','centimeters','Position',[2 2 24 10.0]);
ax1 = axes('Parent',fig,'Units','normalized','Position',[0.09 0.18 0.38 0.74]);
ax2 = axes('Parent',fig,'Units','normalized','Position',[0.57 0.18 0.38 0.74]);

%% ===== (a) Mean lifetime vs temperature =====
hold(ax1,'on');
errorbar(ax1,T_list,AIMD_mean,AIMD_err,'--o','Color',c_AIMD, ...
    'LineWidth',1.8,'MarkerSize',6,'MarkerFaceColor','w','MarkerEdgeColor',c_AIMD, ...
    'CapSize',6,'DisplayName','AIMD');
errorbar(ax1,T_list,NNP_mean,NNP_err,'-s','Color',c_NNP, ...
    'LineWidth',1.8,'MarkerSize',6,'MarkerFaceColor',c_NNP,'MarkerEdgeColor',c_NNP, ...
    'CapSize',6,'DisplayName','HDNNP');

xlabel(ax1,'Temperature, T (K)','FontName',fontName,'FontSize',labelSize);
ylabel(ax1,'$\langle\tau_{\mathrm{HB}}\rangle$ (ps)', ...
    'Interpreter','latex','FontName',fontName,'FontSize',labelSize);
xlim(ax1,[295 455]);
xticks(ax1,300:50:450);
ylim(ax1,[0 6]);
legend(ax1,'Location','northeast','FontName',fontName,'FontSize',legendSize,'Box','off');

%% ===== (b) Arrhenius plot =====
hold(ax2,'on');
errorbar(ax2,invT_data,lnTau_AIMD,err_AIMD_low,err_AIMD_high,'o', ...
    'Color',c_AIMD,'LineWidth',1.3,'MarkerSize',6,'MarkerFaceColor','w', ...
    'MarkerEdgeColor',c_AIMD,'CapSize',6,'LineStyle','none','DisplayName','AIMD');
plot(ax2,invT_line,lnTau_fit_AIMD,'--','Color',c_AIMD,'LineWidth',1.8,'HandleVisibility','off');

errorbar(ax2,invT_data,lnTau_NNP,err_NNP_low,err_NNP_high,'s', ...
    'Color',c_NNP,'LineWidth',1.3,'MarkerSize',6,'MarkerFaceColor',c_NNP, ...
    'MarkerEdgeColor',c_NNP,'CapSize',6,'LineStyle','none','DisplayName','HDNNP');
plot(ax2,invT_line,lnTau_fit_NNP,'-','Color',c_NNP,'LineWidth',1.8,'HandleVisibility','off');

xlabel(ax2,'1/T (10^{-3} K^{-1})','Interpreter','tex','FontName',fontName,'FontSize',labelSize);
ylabel(ax2,'$\ln(\langle\tau_{\mathrm{HB}}\rangle/\mathrm{ps})$','Interpreter','latex', ...
    'FontName',fontName,'FontSize',labelSize);
xlim(ax2,[2.15 3.40]);
%legend(ax2,'Location','northwest','FontName',fontName,'FontSize',legendSize,'Box','off');

%% ===== Consistent axes and panel labels =====
for ax = [ax1 ax2]
    set(ax,'FontName',fontName,'FontSize',tickSize,'LineWidth',axisWidth, ...
        'Box','on','TickDir','in','XMinorTick','off','YMinorTick','off');
    ax.Toolbar.Visible = 'off';
    grid(ax,'off');
end

text(ax1,-0.15,1.03,'(a)','Units','normalized','FontName',fontName, ...
    'FontSize',panelSize,'FontWeight','bold','Interpreter','none','Clipping','off');
text(ax2,-0.15,1.03,'(b)','Units','normalized','FontName',fontName, ...
    'FontSize',panelSize,'FontWeight','bold','Interpreter','none','Clipping','off');

%% ===== Export =====
exportgraphics(fig,'save/fig9_4_2_2_2_b_hb_lifetime_arrhenius.pdf','ContentType','vector');
exportgraphics(fig,'save/fig9_4_2_2_2_b_hb_lifetime_arrhenius_600dpi.png','Resolution',600);

fprintf('\n===== Arrhenius Activation Energy =====\n');
fprintf('AIMD : %.3f kJ/mol (R^2 = %.4f)\n',Ea_AIMD,R2_AIMD);
fprintf('HDNNP: %.3f kJ/mol (R^2 = %.4f)\n',Ea_NNP,R2_NNP);
fprintf('=======================================\n');

%% =========================================================
% Local Functions (서브 함수들)
%% =========================================================

% ---------------------------------------------------------
% 1. 앙상블 평균 계산 및 전체 로직 제어 함수
% ---------------------------------------------------------
function [data_struct, mean_tau, err_tau] = process_ensemble_full(files_array, T_list, nSeeds, nT, fit_tmin, use_cutoff, max_t)
    % 결과를 저장할 구조체 초기화
    data_struct = struct('T', cell(nT,1), 't_mean', [], 'Ci_mean', [], 'Cc_mean', [], 'Cc_fit', [], 'fit_success', false);
    mean_tau = NaN(nT, 1);
    err_tau  = NaN(nT, 1);
    
    for iT = 1:nT % 각 온도별로 반복
        data_struct(iT).T = T_list(iT);
        cc_vals = []; % 각 Seed에서 추출한 lifetime 값들을 모아둘 배열
        all_t = []; all_Ci = []; all_Cc = [];
        valid_seeds = 0; % 실제로 성공적으로 읽어온 폴더 개수 카운트
        
        for iS = 1:nSeeds % 1번 폴더부터 10번 폴더까지 반복 탐색
            fname = files_array(iS, iT);
            
            % 경로가 비어있지 않고, 파일이 실제로 존재할 때만 로직 실행 (에러 방지)
            if fname ~= "" && exist(char(fname), 'file')
                [t, Ci, Cc] = load_acf_file(fname, use_cutoff, max_t);
                if isempty(t), continue; end % 빈 파일이면 통과
                
                valid_seeds = valid_seeds + 1;
                
                % 각 Seed 데이터에 대해 KWW(늘어진 지수함수) 피팅 수행
                [fit_cc, ~] = fit_kww_fixedA(t, Cc, fit_tmin);
                if fit_cc.success
                    cc_vals(end+1) = fit_cc.mean_ps; % 피팅이 성공하면 수명값을 배열에 추가
                end
                
                % [보간법(Interpolation) 적용 로직]
                % 각 시뮬레이션마다 프레임 개수가 미세하게 1~2개 다를 수 있습니다.
                % 이를 무시하고 배열을 합치면 에러가 나므로, 기준 축(all_t)에 맞춰
                % 데이터를 보간하여(늘리거나 줄여서) 규격화된 상태로 합칩니다.
                if isempty(all_t)
                    all_t = t; % 첫 번째 파일을 기준 시간 축으로 삼음
                    all_Ci = Ci;
                    all_Cc = Cc;
                else
                    Ci_interp = interp1(t, Ci, all_t, 'linear', 'extrap');
                    Cc_interp = interp1(t, Cc, all_t, 'linear', 'extrap');
                    all_Ci = [all_Ci, Ci_interp];
                    all_Cc = [all_Cc, Cc_interp];
                end
            end
        end
        
        % 온도별로 몇 개의 파일을 찾아 합쳤는지 화면에 출력
        fprintf(' -> [%d K] %d개의 데이터 병합 완료\n', T_list(iT), valid_seeds);
        
        % 온도별 모든 Seed 처리가 끝난 후 통계량 도출
        if ~isempty(cc_vals)
            mean_tau(iT) = mean(cc_vals); % N개의 수명값들의 평균(Mean)
            
            % [핵심] 표준오차(SEM) 계산식: 표준편차 / sqrt(표본 개수)
            % 이 공식 덕분에 N=10인 300K 구간의 에러바가 신뢰도를 얻고 작아집니다.
            err_tau(iT)  = std(cc_vals) / sqrt(length(cc_vals));
            
            % 평균 ACF 곡선 도출
            data_struct(iT).t_mean  = all_t;
            data_struct(iT).Ci_mean = mean(all_Ci, 2);
            data_struct(iT).Cc_mean = mean(all_Cc, 2);
            
            % 플롯용 평균 곡선을 위한 피팅
            [fit_mean, yfit_mean] = fit_kww_fixedA(all_t, data_struct(iT).Cc_mean, fit_tmin);
            data_struct(iT).Cc_fit = yfit_mean;
            data_struct(iT).fit_success = fit_mean.success;
        end
    end
end

% ---------------------------------------------------------
% 2. 텍스트 파일 데이터 로드 함수
% ---------------------------------------------------------
function [t, Ci, Cc] = load_acf_file(filename, use_cutoff, max_t)
    opts = detectImportOptions(filename, 'FileType', 'text');
    opts.DataLines = [2 Inf]; % Fortran 출력 포맷 특성상 1번째 줄 무시
    raw = readmatrix(filename, opts);
    if isempty(raw) || size(raw,1) < 5
        t=[]; Ci=[]; Cc=[]; return;
    end
    raw = raw(:,1:3); % Time, Ci, Cc 컬럼 추출
    raw = raw(all(isfinite(raw),2),:);
    raw = sortrows(raw,1); % 시간 순 정렬
    
    % 사용자가 설정한 최대 시간(max_t)까지만 잘라서 반환
    if nargin == 3 && use_cutoff
        raw = raw(raw(:,1) <= max_t, :);
    end
    t = raw(:,1); Ci = raw(:,2); Cc = raw(:,3);
end

% ---------------------------------------------------------
% 3. KWW (Kohlrausch-Williams-Watts) Stretched Exponential 피팅 함수
% ---------------------------------------------------------
% 순수한 물의 수소결합은 단순 지수감소가 아니라 약간 늘어진 형태를 띱니다.
% 공식: f(t) = exp(-(t/tau)^beta)
function [fitout, yfit] = fit_kww_fixedA(t, yraw, fit_tmin)
    fitout = struct('tau_ps',NaN,'beta',NaN,'mean_ps',NaN, 'R2',NaN,'success',false);
    yfit = NaN(size(yraw));
    
    % 피팅 대상 필터링 (fit_tmin 이후, 0 이상인 데이터만)
    mask = isfinite(t) & isfinite(yraw) & (t >= fit_tmin) & (yraw > 0);
    if nnz(mask) < 8, return; end % 데이터가 너무 적으면 포기
    x = t(mask); y = yraw(mask);
    
    % fminsearch를 사용한 비선형 최소제곱법 피팅 (초기값 설정)
    tau0 = max(trapz(t, max(yraw,0)), 0.5);
    beta0 = 0.7;
    q0 = [log(tau0), log(beta0/(1-beta0))]; % 양수 유지를 위해 log 및 logit 변환 사용
    
    model_q = @(q, x) exp( -(x ./ exp(q(1))).^(1./(1+exp(-q(2)))) );
    obj = @(q) sum((y - model_q(q, x)).^2);
    options = optimset('Display','off', 'TolX',1e-8, 'TolFun',1e-10, 'MaxFunEvals',1e5, 'MaxIter',1e4);
    
    [qbest, ~, exitflag] = fminsearch(obj, q0, options);
    
    % 피팅된 변수(파라미터) 복원
    tau_fit = exp(qbest(1));
    beta_fit = 1 / (1 + exp(-qbest(2)));
    yfit = exp( -(t ./ tau_fit).^beta_fit );
    
    % R-square (설명력) 계산
    SSR = sum((y - yfit(mask)).^2); SST = sum((y - mean(y)).^2);
    if SST > 0, R2 = 1 - SSR / SST; else, R2 = NaN; end
    
    % KWW 함수에서 진짜 평균 수명값(Mean relaxation time)을 계산하는 감마(gamma) 공식
    mean_tau = (tau_fit / beta_fit) * gamma(1 / beta_fit);
    
    ok = isfinite(tau_fit) && isfinite(beta_fit) && isfinite(mean_tau) && ...
         tau_fit > 0 && beta_fit > 0 && beta_fit < 1 && isfinite(R2);
    
    fitout.tau_ps = tau_fit; fitout.beta = beta_fit; fitout.mean_ps = mean_tau;
    fitout.R2 = R2; fitout.success = ok && (exitflag > 0);
end

% ---------------------------------------------------------
% 4. Arrhenius 수식 피팅을 통한 활성화 에너지(Ea) 도출 함수
% ---------------------------------------------------------
function [Ea_kJmol, p, R2, invT_line, tau_line] = fit_arrhenius_lifetime(T, tau)
    T = T(:); tau = tau(:);
    mask = isfinite(T) & isfinite(tau) & T > 0 & tau > 0;
    T = T(mask); tau = tau(mask);
    R_kJ = 8.314462618e-3; % 기체 상수 (kJ/mol*K)
    
    % Arrhenius 공식 선형화: ln(tau) = (Ea / RT) + ln(tau_0)
    % y = mx + c 형태의 1차 함수로 변환 (x = 1000/T, y = ln(tau))
    x = 1000 ./ T; y = log(tau);
    p = polyfit(x, y, 1);
    
    SSres = sum((y - polyval(p, x)).^2); SStot = sum((y - mean(y)).^2);
    if SStot > 0, R2 = 1 - SSres / SStot; else, R2 = NaN; end
    
    % 기울기 m = Ea / (1000 * R) 이므로, Ea = m * 1000 * R
    Ea_kJmol = p(1) * 1000 * R_kJ; 
    
    % 화면에 부드러운 예측선을 그리기 위한 좌표 생성
    invT_line = linspace(min(x)*0.98, max(x)*1.02, 200);
    tau_line = exp(polyval(p, invT_line));
end