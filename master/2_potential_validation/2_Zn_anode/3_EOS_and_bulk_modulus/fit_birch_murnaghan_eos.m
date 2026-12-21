%% Birch-Murnaghan Equation of State - DFT vs HDNNP
% Fits energy-volume data using the third-order Birch-Murnaghan EOS.
% Calculates equilibrium volume and bulk modulus.
% Compares DFT and HDNNP energy-volume curves.

clear; clc; close all;

%% ===== 1. Data loading =====
nnp_curve = readmatrix("Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/2_BM/5_iso/ev_data.txt",'CommentStyle',"#");
dft_curve = readmatrix("Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/0_2_BM_AIMD/new_nsw_99/EV_data_new.txt",'CommentStyle',"#");

nnp_fit = readmatrix("Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/2_BM/5_iso/ev_data_edit.txt",'CommentStyle',"#");
dft_fit = readmatrix("Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/0_2_BM_AIMD/new_nsw_99/EV_data_new_edit.txt",'CommentStyle',"#");

% Normalize energy and volume per atom.
% HDNNP: 100 atoms; DFT: 2 atoms.
V_nnp_c = nnp_curve(:,2)/100; E_nnp_c = nnp_curve(:,3)/100;
V_dft_c = dft_curve(:,3)/2;   E_dft_c = dft_curve(:,2)/2;

V_nnp_f = nnp_fit(:,2)/100;   E_nnp_f = nnp_fit(:,3)/100;
V_dft_f = dft_fit(:,3)/2;     E_dft_f = dft_fit(:,2)/2;

%% ===== 2. 3rd-order Birch-Murnaghan EOS =====
% Fitting parameters: x = [E0, V0, B0, B0_prime]
% E0: Equilibrium energy (eV/atom)
% V0: Equilibrium volume (Angstrom^3/atom)
% B0: Bulk modulus (eV/Angstrom^3)
% B0_prime: Pressure derivative of bulk modulus (dimensionless)
bm_eos = @(x,V) x(1) + (9/16)*x(3)*x(2).*((x(2)./V).^(2/3)-1).^2.*(6-4*(x(2)./V).^(2/3)+x(4)*((x(2)./V).^(2/3)-1));
options = optimset('MaxFunEvals',1e5,'MaxIter',1e4,'TolX',1e-8,'TolFun',1e-10,'Display','off');

%% ===== 3. Final B0 fitting: 0.95-1.04 =====
coeffs = polyfit(V_nnp_f,E_nnp_f,2);
V0_guess = -coeffs(2)/(2*coeffs(1));
B0_guess = V0_guess*2*coeffs(1);
x0 = [min(E_nnp_f),V0_guess,B0_guess,4.0];
error_nnp = @(x) sum((bm_eos(x,V_nnp_f)-E_nnp_f).^2);
x_nnp_f = fminsearch(error_nnp,x0,options);
V0_nnp_final = x_nnp_f(2);
B0_nnp_final = x_nnp_f(3)*160.21766208;

coeffs = polyfit(V_dft_f,E_dft_f,2);
V0_guess = -coeffs(2)/(2*coeffs(1));
B0_guess = V0_guess*2*coeffs(1);
x0 = [min(E_dft_f),V0_guess,B0_guess,4.0];
error_dft = @(x) sum((bm_eos(x,V_dft_f)-E_dft_f).^2);
x_dft_f = fminsearch(error_dft,x0,options);
V0_dft_final = x_dft_f(2);
B0_dft_final = x_dft_f(3)*160.21766208;

fprintf('\n===== Birch-Murnaghan EOS: 0.95-1.04 =====\n');
fprintf('DFT   : B0 = %.2f GPa, V0 = %.4f Å^3/atom\n',B0_dft_final,V0_dft_final);
fprintf('HDNNP : B0 = %.2f GPa, V0 = %.4f Å^3/atom\n',B0_nnp_final,V0_nnp_final);
fprintf('============================================\n\n');

%% ===== 4. Curve fitting: 0.95-1.05 =====
coeffs = polyfit(V_nnp_c,E_nnp_c,2);
V0_guess = -coeffs(2)/(2*coeffs(1));
B0_guess = V0_guess*2*coeffs(1);
x0 = [min(E_nnp_c),V0_guess,B0_guess,4.0];
error_nnp_c = @(x) sum((bm_eos(x,V_nnp_c)-E_nnp_c).^2);
x_nnp_c = fminsearch(error_nnp_c,x0,options);

coeffs = polyfit(V_dft_c,E_dft_c,2);
V0_guess = -coeffs(2)/(2*coeffs(1));
B0_guess = V0_guess*2*coeffs(1);
x0 = [min(E_dft_c),V0_guess,B0_guess,4.0];
error_dft_c = @(x) sum((bm_eos(x,V_dft_c)-E_dft_c).^2);
x_dft_c = fminsearch(error_dft_c,x0,options);

E_nnp_shift = E_nnp_c - x_nnp_c(1);
E_dft_shift = E_dft_c - x_dft_c(1);

V_line = linspace(13.5,17.0,300);
E_line_nnp = bm_eos(x_nnp_c,V_line) - x_nnp_c(1);
E_line_dft = bm_eos(x_dft_c,V_line) - x_dft_c(1);

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';
labelSize = 15;
tickSize = 14;
legendSize = 13;

c_DFT = 'k';
c_HDNNP = '#D55E00';

lw_DFT = 1.8;
lw_HDNNP = 2.0;
markerSize = 7;
axisWidth = 1.2;

%% ===== 6. Figure: E-V curve =====
fig = figure('Color','w','Position',[200 150 700 540]);
hold on;

plot(V_dft_c,E_dft_shift,'o', ...
    'Color',c_DFT, ...
    'MarkerSize',markerSize, ...
    'MarkerFaceColor','w', ...
    'MarkerEdgeColor',c_DFT, ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

plot(V_nnp_c,E_nnp_shift,'s', ...
    'Color',c_HDNNP, ...
    'MarkerSize',markerSize, ...
    'MarkerFaceColor',c_HDNNP, ...
    'MarkerEdgeColor',c_HDNNP, ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

plot(V_line,E_line_dft,'--', ...
    'Color',c_DFT, ...
    'LineWidth',lw_DFT, ...
    'HandleVisibility','off');

plot(V_line,E_line_nnp,'-', ...
    'Color',c_HDNNP, ...
    'LineWidth',lw_HDNNP, ...
    'HandleVisibility','off');

hDFT = plot(nan,nan,'--o', ...
    'Color',c_DFT, ...
    'LineWidth',lw_DFT, ...
    'MarkerSize',markerSize, ...
    'MarkerEdgeColor',c_DFT, ...
    'MarkerFaceColor','w', ...
    'DisplayName','DFT');

hHDNNP = plot(nan,nan,'-s', ...
    'Color',c_HDNNP, ...
    'LineWidth',lw_HDNNP, ...
    'MarkerSize',markerSize, ...
    'MarkerEdgeColor',c_HDNNP, ...
    'MarkerFaceColor',c_HDNNP, ...
    'DisplayName','HDNNP');

xlabel('Volume, $V$ (\AA$^3$/atom)', ...
    'Interpreter','latex', ...
    'FontSize',labelSize);

ylabel('Relative energy, $\Delta E$ (eV/atom)', ...
    'Interpreter','latex', ...
    'FontSize',labelSize);

xlim([13.5 17.0]);
ylim([-0.005 0.060]);

legend([hDFT hHDNNP], ...
    'Location','northeast', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Box','off');

ax = gca;
set(ax, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'TickDir','in', ...
    'XMinorTick','on', ...
    'YMinorTick','on', ...
    'TickLabelInterpreter','latex', ...
    'Box','on');

grid off;
hold off;

%% ===== 7. Export =====
ax.Toolbar.Visible = 'off';
drawnow;

exportgraphics(fig,'save/fig5_4_2_1_2_zn_ev_curve.pdf','ContentType','vector');
exportgraphics(fig,'save/fig5_4_2_1_2_zn_ev_curve_600dpi.png','Resolution',600);