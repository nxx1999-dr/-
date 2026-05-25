EFGM_Cantilever2D 文件说明
============================================================

一、作业目标
------------------------------------------------------------
本程序用于求解题目给出的二维铁木辛柯悬臂梁平面应力问题：
L = 10 m, d = 1 m, E = 1e9 Pa, nu = 0.25, P = 10 N/m。
程序采用 EFGM 无网格伽辽金法求解区域内应力，并采用 FEM 四节点单元
在不同网格密度下进行误差对比。主要评价量为：
1. sigma_xx
2. sigma_xy

二、运行方式
------------------------------------------------------------
1. 将本文件夹加入 MATLAB 当前路径。
2. 在 MATLAB 命令行运行：

   Main_Cantilever2D

3. 程序运行后会在 results 文件夹中生成：
   - EFGM_sigma_xx_contour.png/svg
   - EFGM_sigma_xy_contour.png/svg
   - section_sigma_xx.png/svg
   - section_sigma_xy.png/svg
   - stress_error_convergence.png/svg
   - FEM_error_table.csv

三、主要文件说明
------------------------------------------------------------
Main_Cantilever2D.m
    主程序。定义几何、材料、荷载、EFGM 参数和 FEM 网格密度，
    调用 EFGM 与 FEM 求解，并输出误差表和图片。

BuildModel2D.m
    生成 EFGM 节点、矩形背景积分单元和支持域半径。
    对应老师一维程序中的 BuildModelps.m。

MLS_SF2D.m
    二维移动最小二乘 MLS 形函数程序。
    将一维基函数 [1,x] 扩展为二维基函数 [1,x,y]。

NodeInSupport2D.m
    搜索某个计算点的支持域节点。

BoundaryCondition2D.m
    构造 EFGM 外力向量和位移约束矩阵。
    EFGM 形函数不是插值型，因此采用拉格朗日乘子法施加边界条件。

SolveEquationEFGM2D.m
    组装 EFGM 刚度矩阵并求解增广方程。

FEMSolveEquation2D.m
    四节点 Q4 有限元求解程序，用于不同网格密度对比。

BuildFEMMesh2D.m
    生成 FEM 网格。

StressExact2D.m
    题目给定解析应力解：sigma_xx、sigma_yy、sigma_xy。

RightEndTraction2D.m
    右端边界力函数。默认 exact_parabolic，与解析解一致。
    如需使用均布力，可在 Main_Cantilever2D.m 中设置：
    loadType = 'uniform';

ErrorEstimationEFGM2D.m
    计算 EFGM 的 sigma_xx 和 sigma_xy 相对 L2 误差。

ErrorEstimationFEM2D.m
    计算 FEM 的 sigma_xx 和 sigma_xy 相对 L2 误差。

PlotResult2D.m
    绘制应力云图、截面应力曲线和误差收敛图。

GetGS.m / LagrangeBasis.m / Quadrature.m
    高斯积分点、Lagrange 形函数和积分权重工具函数。

四、与老师一维程序的主要区别
------------------------------------------------------------
1. 问题维度由 1D 杆件扩展为 2D 矩形梁。
2. 自由度由每个节点 1 个位移 u 扩展为每个节点 2 个位移 ux、uy。
3. MLS 基函数由 [1,x] 扩展为 [1,x,y]。
4. 刚度矩阵由 E*dphi_dx*dphi_dx 扩展为 B'*D*B。
5. 本质边界条件由单点 u=0 扩展为左端 ux=0 和左端中点 uy=0。
6. 误差评价由一维应力误差扩展为 sigma_xx、sigma_xy 的二维相对 L2 误差。

五、报告中可写的核心结论方向
------------------------------------------------------------
1. FEM 随网格加密，sigma_xx 和 sigma_xy 的相对误差通常下降。
2. EFGM 由于 MLS 近似具有较好的光滑性，应力场比低阶 FEM 更平滑。
3. sigma_xy 对边界荷载形式和网格密度更敏感，因此其误差通常比 sigma_xx 更难收敛。
4. 若采用 uniform 荷载与题目解析解比较，右端局部误差会偏大；若采用
   exact_parabolic 荷载，则更适合验证数值方法本身的应力计算精度。
