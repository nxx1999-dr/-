function PlotResult2D(uEFG, femResults, errEFG, errFEMTable)
% ================================================================
% 功能：绘制应力云图、路径对比图和误差收敛图
% 输出目录：./results
% ================================================================

global L d;

if ~exist('results','dir')
    mkdir('results');
end

set(0,'DefaultAxesFontName','Times New Roman');
set(0,'DefaultTextFontName','Times New Roman');
set(0,'DefaultAxesFontSize',10);

% -------------------------- EFGM 应力云图 -----------------------
nxp = 121;
nyp = 31;
xv = linspace(0,L,nxp);
yv = linspace(-d/2,d/2,nyp);
[X,Y] = meshgrid(xv,yv);
SXX = zeros(size(X));
SXY = zeros(size(X));

for j = 1:nyp
    for i = 1:nxp
        s = EFGMStressAtPoint2D(uEFG,[X(j,i),Y(j,i)]);
        SXX(j,i) = s(1);
        SXY(j,i) = s(3);
    end
end

figure('Color','w');
contourf(X,Y,SXX,24,'LineColor','none'); colorbar;
xlabel('x / m'); ylabel('y / m');
title('EFGM stress contour: \sigma_{xx}');
axis equal tight;
print(gcf,fullfile('results','EFGM_sigma_xx_contour.png'),'-dpng','-r300');
print(gcf,fullfile('results','EFGM_sigma_xx_contour.svg'),'-dsvg');

figure('Color','w');
contourf(X,Y,SXY,24,'LineColor','none'); colorbar;
xlabel('x / m'); ylabel('y / m');
title('EFGM stress contour: \sigma_{xy}');
axis equal tight;
print(gcf,fullfile('results','EFGM_sigma_xy_contour.png'),'-dpng','-r300');
print(gcf,fullfile('results','EFGM_sigma_xy_contour.svg'),'-dsvg');

% -------------------------- FEM 应力云图（最细网格） -----------------------
femFine = femResults{end};
SXX_fem = zeros(size(X));
SXY_fem = zeros(size(X));
for j = 1:nyp
    for i = 1:nxp
        sF = FEMStressAtPoint2D(femFine,[X(j,i),Y(j,i)]);
        SXX_fem(j,i) = sF(1);
        SXY_fem(j,i) = sF(3);
    end
end

figure('Color','w');
contourf(X,Y,SXX_fem,24,'LineColor','none'); colorbar;
xlabel('x / m'); ylabel('y / m');
title('FEM stress contour: \sigma_{xx}');
axis equal tight;
print(gcf,fullfile('results','FEM_sigma_xx_contour.png'),'-dpng','-r300');
print(gcf,fullfile('results','FEM_sigma_xx_contour.svg'),'-dsvg');

figure('Color','w');
contourf(X,Y,SXY_fem,24,'LineColor','none'); colorbar;
xlabel('x / m'); ylabel('y / m');
title('FEM stress contour: \sigma_{xy}');
axis equal tight;
print(gcf,fullfile('results','FEM_sigma_xy_contour.png'),'-dpng','-r300');
print(gcf,fullfile('results','FEM_sigma_xy_contour.svg'),'-dsvg');

% -------------------------- 截面应力曲线 -------------------------
% 选取梁中截面 x = L/2，对比解析解、EFGM、最细 FEM。
xsec = L/2;
yline = linspace(-d/2,d/2,101);
sxxExact = zeros(size(yline));
sxyExact = zeros(size(yline));
sxxEFG   = zeros(size(yline));
sxyEFG   = zeros(size(yline));
sxxFEM   = zeros(size(yline));
sxyFEM   = zeros(size(yline));

femFine = femResults{end};

for k = 1:length(yline)
    gpos = [xsec, yline(k)];
    sEx = StressExact2D(gpos);
    sE  = EFGMStressAtPoint2D(uEFG,gpos);
    sF  = FEMStressAtPoint2D(femFine,gpos);

    sxxExact(k) = sEx(1);
    sxyExact(k) = sEx(3);
    sxxEFG(k)   = sE(1);
    sxyEFG(k)   = sE(3);
    sxxFEM(k)   = sF(1);
    sxyFEM(k)   = sF(3);
end

figure('Color','w'); hold on; box on;
plot(sxxExact,yline,'k-','LineWidth',2.0);
plot(sxxEFG,yline,'b--','LineWidth',1.6);
plot(sxxFEM,yline,'r-.','LineWidth',1.6);
xlabel('\sigma_{xx} / Pa'); ylabel('y / m');
title('Stress comparison at x = L/2');
legend('Exact','EFGM','FEM finest','Location','best');
print(gcf,fullfile('results','section_sigma_xx.png'),'-dpng','-r300');
print(gcf,fullfile('results','section_sigma_xx.svg'),'-dsvg');

figure('Color','w'); hold on; box on;
plot(sxyExact,yline,'k-','LineWidth',2.0);
plot(sxyEFG,yline,'b--','LineWidth',1.6);
plot(sxyFEM,yline,'r-.','LineWidth',1.6);
xlabel('\sigma_{xy} / Pa'); ylabel('y / m');
title('Stress comparison at x = L/2');
legend('Exact','EFGM','FEM finest','Location','best');
print(gcf,fullfile('results','section_sigma_xy.png'),'-dpng','-r300');
print(gcf,fullfile('results','section_sigma_xy.svg'),'-dsvg');

% -------------------------- FEM 误差收敛图 ----------------------
nodeNums = errFEMTable(:,3);
errSxx = errFEMTable(:,4);
errSxy = errFEMTable(:,5);

figure('Color','w'); hold on; box on;
plot(nodeNums,errSxx,'ko-','LineWidth',1.5,'MarkerFaceColor','w');
plot(nodeNums,errSxy,'ks--','LineWidth',1.5,'MarkerFaceColor','w');
plot([min(nodeNums),max(nodeNums)],[errEFG.sxx,errEFG.sxx],'b-','LineWidth',1.3);
plot([min(nodeNums),max(nodeNums)],[errEFG.sxy,errEFG.sxy],'r-','LineWidth',1.3);
set(gca,'XScale','log','YScale','log');
xlabel('Number of FEM nodes');
ylabel('Relative L2 stress error');
title('FEM mesh-density error comparison');
legend('FEM \sigma_{xx}','FEM \sigma_{xy}', ...
       'EFGM \sigma_{xx}','EFGM \sigma_{xy}', 'Location','best');
print(gcf,fullfile('results','stress_error_convergence.png'),'-dpng','-r300');
print(gcf,fullfile('results','stress_error_convergence.svg'),'-dsvg');
end
