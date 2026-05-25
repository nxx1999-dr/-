clear; close all; clc; warning off;
% ================================================================
% 大作业：铁木辛柯悬臂梁二维平面应力问题
% 方法：EFGM 无网格伽辽金法 + FEM 四节点等参单元对比
%
% 几何参数：L = 10 m, d = 1 m
% 材料参数：E = 1e9 Pa, nu = 0.25
% 荷载参数：P = 10 N/m，表示右端竖向合力大小
%
% 说明：
% 1. 为了与题目给出的解析应力完全对应，默认右端采用解析解
%    对应的抛物线剪力边界 traction，即 t_y = sigma_xy(L,y)。
% 2. 如果老师要求严格使用“均布力”，可将 loadType 改为 'uniform'。
%    但此时右端局部边界与题目解析解并不完全一致，误差会偏大。
% ================================================================

tic;

% -------------------------- 全局变量 ----------------------------
global E nu L d P Dmat stressState;
global nxEFG nyEFG dmax gsorder mindistance;
global x cell support;

% -------------------------- 基本参数 ----------------------------
L  = 10.0;          % 梁长，m
d  = 1.0;           % 梁高，m
E  = 1.0e9;         % 弹性模量，Pa
nu = 0.25;          % 泊松比
P  = 10.0;          % 右端竖向合力，N/m
stressState = 'PLANE_STRESS';

% 平面应力本构矩阵：sigma = D * epsilon
Dmat = E/(1-nu^2) * [1,  nu, 0;
                     nu, 1,  0;
                     0,  0,  (1-nu)/2];

% -------------------------- EFGM 参数 ---------------------------
% 背景积分网格与节点布置。nxEFG/nyEFG 越大，结果越精细，但计算越慢。
nxEFG = 40;
nyEFG = 6;

% 支持域系数。二维 MLS 至少需要 3 个非共线节点，建议 2.5~3.5。
dmax  = 2.8;

% 高斯积分阶数。二维 Q4 背景单元使用 gsorder × gsorder 积分。
gsorder = 3;

% 避免除零的小量
mindistance = 1.0e-12;

% 右端荷载形式：'exact_parabolic' 或 'uniform'
loadType = 'exact_parabolic';

% -------------------------- EFGM 求解 ---------------------------
fprintf('%.4f  Build EFGM background cells and nodes\n', toc);
BuildModel2D;

fprintf('%.4f  Solve EFGM system\n', toc);
uEFG = SolveEquationEFGM2D(loadType);

fprintf('%.4f  Estimate EFGM stress error\n', toc);
errEFG = ErrorEstimationEFGM2D(uEFG);

% -------------------------- FEM 网格密度对比 ---------------------
% 每一行表示一个 FEM 网格：[x方向单元数, y方向单元数]
% 建议保持 nx/ny ≈ L/d = 10，使单元形状不要过于畸变。
femCases = [20, 2;
            40, 4;
            80, 8];

% 使用 builtin('cell',...) 避免与全局变量 `cell` 冲突
femResults = builtin('cell', size(femCases,1), 1);
errFEMTable = zeros(size(femCases,1),5);

for k = 1:size(femCases,1)
    nxF = femCases(k,1);
    nyF = femCases(k,2);
    fprintf('%.4f  Solve FEM case %d: nx = %d, ny = %d\n', toc, k, nxF, nyF);

    fem = FEMSolveEquation2D(nxF, nyF, loadType);
    err = ErrorEstimationFEM2D(fem);

    femResults{k} = fem;
    errFEMTable(k,:) = [nxF, nyF, fem.nodeNum, err.sxx, err.sxy];
end

% -------------------------- 输出误差表 ---------------------------
fprintf('\n================ Stress error summary ================\n');
fprintf('EFGM: nodes = %d, cells = %d, err(sxx) = %.6e, err(sxy) = %.6e\n', ...
        size(x,1), size(cell,1), errEFG.sxx, errEFG.sxy);
fprintf('------------------------------------------------------\n');
fprintf('FEM-nx   FEM-ny   nodes      err(sxx)        err(sxy)\n');
for k = 1:size(errFEMTable,1)
    fprintf('%5d   %5d   %5d   %.6e   %.6e\n', ...
        errFEMTable(k,1), errFEMTable(k,2), errFEMTable(k,3), ...
        errFEMTable(k,4), errFEMTable(k,5));
end
fprintf('======================================================\n\n');

% 保存误差表，便于写报告
if ~exist('results','dir')
    mkdir('results');
end
T = array2table(errFEMTable, ...
    'VariableNames', {'nx','ny','nodeNum','relErr_sigma_xx','relErr_sigma_xy'});
writetable(T, fullfile('results','FEM_error_table.csv'));

% -------------------------- 绘图 -------------------------------
PlotResult2D(uEFG, femResults, errEFG, errFEMTable);

fprintf('%.4f  Calculation finished. Figures are saved in ./results\n', toc);
