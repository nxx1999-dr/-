function [phi,dphix,dphiy] = MLS_SF2D(gpos,v)
% ================================================================
% 功能：计算二维 MLS 形函数及其一阶导数
%
% 与 1D 程序 MLS_SF1D.m 的对应关系：
% 1D 基函数：p(x) = [1, x]^T
% 2D 基函数：p(x,y) = [1, x, y]^T
%
% 输入：
%   gpos : 当前计算点坐标 [x, y]
%   v    : 支持域节点编号
% 输出：
%   phi   : 1 × n 支持域形函数
%   dphix : 1 × n 形函数对 x 的导数
%   dphiy : 1 × n 形函数对 y 的导数
% ================================================================

global x support mindistance;

Lnum = length(v);
phi   = zeros(1,Lnum);
dphix = zeros(1,Lnum);
dphiy = zeros(1,Lnum);

% 节点处基函数 p_i = [1, x_i, y_i]^T
pNode = [ones(1,Lnum); x(v,1)'; x(v,2)'];

% 当前计算点处 p(x,y) 及其导数
px   = [1; gpos(1); gpos(2)];
dpx  = [0; 1; 0];
dpy  = [0; 0; 1];

w    = zeros(1,Lnum);
dwdx = zeros(1,Lnum);
dwdy = zeros(1,Lnum);

for i = 1:Lnum
    xi = x(v(i),1);
    yi = x(v(i),2);
    di = support(v(i));

    rx = gpos(1) - xi;
    ry = gpos(2) - yi;
    dist = sqrt(rx^2 + ry^2);
    r = dist/di;

    if r <= 1.0
        % 四次 spline 权函数
        w(i) = 1 - 6*r^2 + 8*r^3 - 3*r^4;
        dwdr = -12*r + 24*r^2 - 12*r^3;

        if dist < mindistance
            drdx = 0.0;
            drdy = 0.0;
        else
            drdx = rx/(di*dist);
            drdy = ry/(di*dist);
        end

        dwdx(i) = dwdr * drdx;
        dwdy(i) = dwdr * drdy;
    else
        w(i) = 0.0;
        dwdx(i) = 0.0;
        dwdy(i) = 0.0;
    end
end

% 组装 MLS 矩阵 A, B 及其导数
A    = zeros(3,3);
dAdx = zeros(3,3);
dAdy = zeros(3,3);
B    = zeros(3,Lnum);
dBdx = zeros(3,Lnum);
dBdy = zeros(3,Lnum);

for i = 1:Lnum
    pi = pNode(:,i);
    A    = A    + w(i)    * (pi*pi');
    dAdx = dAdx + dwdx(i) * (pi*pi');
    dAdy = dAdy + dwdy(i) * (pi*pi');

    B(:,i)    = w(i)    * pi;
    dBdx(:,i) = dwdx(i) * pi;
    dBdy(:,i) = dwdy(i) * pi;
end

% 求逆。若支持域过小导致条件数较差，使用 pinv 作为保护。
if rcond(A) < 1.0e-12
    Ainv = pinv(A);
else
    Ainv = inv(A);
end

dAinvdx = -Ainv*dAdx*Ainv;
dAinvdy = -Ainv*dAdy*Ainv;

% MLS 形函数：phi = p^T A^{-1} B
phi = px' * Ainv * B;

% 一阶导数
dphix = dpx' * Ainv * B + px' * dAinvdx * B + px' * Ainv * dBdx;
dphiy = dpy' * Ainv * B + px' * dAinvdy * B + px' * Ainv * dBdy;
end
