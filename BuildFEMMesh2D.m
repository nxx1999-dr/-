function [xfem,cellfem] = BuildFEMMesh2D(nx,ny)
% ================================================================
% 功能：生成 FEM 四节点矩形单元网格
% ================================================================

global L d;

nodeNum = (nx+1)*(ny+1);
xfem = zeros(nodeNum,2);

count = 0;
for j = 1:(ny+1)
    yj = -d/2 + (j-1)*d/ny;
    for i = 1:(nx+1)
        xi = (i-1)*L/nx;
        count = count + 1;
        xfem(count,:) = [xi, yj];
    end
end

cellfem = zeros(nx*ny,4);
count = 0;
for j = 1:ny
    for i = 1:nx
        n1 = (j-1)*(nx+1) + i;
        n2 = n1 + 1;
        n4 = j*(nx+1) + i;
        n3 = n4 + 1;
        count = count + 1;
        cellfem(count,:) = [n1,n2,n3,n4];
    end
end
end
