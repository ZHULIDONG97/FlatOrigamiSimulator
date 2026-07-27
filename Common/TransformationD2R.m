function J = TransformationD2R(nei,nv,iRotation,x,y,z,creaseRows)
%TRANSFORMATIOND2R Map nodal displacements to infinitesimal crease rotations.

% Preserve the dense full-Jacobian output required by pinv and null.
returnSparse = nargin >= 7;
if returnSparse
    creaseRows = creaseRows(:);
    rowIndices = zeros(12*numel(creaseRows),1);
    columnIndices = zeros(12*numel(creaseRows),1);
    values = zeros(12*numel(creaseRows),1);
else
    creaseRows = (1:nei)';
    J = zeros(nei,3*nv);
end

for activeIndex = 1:numel(creaseRows)
    i = creaseRows(activeIndex);

    i1=iRotation(i,1);
    i2=iRotation(i,2);
    i3=iRotation(i,3);
    i4=iRotation(i,4);

    x1=x(i1);  y1=y(i1);  z1=z(i1);
    x2=x(i2);  y2=y(i2);  z2=z(i2);
    x3=x(i3);  y3=y(i3);  z3=z(i3);
    x4=x(i4);  y4=y(i4);  z4=z(i4);

    rij=[x1-x2,y1-y2,z1-z2];
    rkj=[x3-x2,y3-y2,z3-z2];
    rkl=[x3-x4,y3-y4,z3-z4];

    m=cross(rkj,rij);
    n=cross(rkj,rkl);

    lm=norm(m);
    ln=norm(n);
    lrkj=norm(rkj);

    dthetadxi=(lrkj/lm^2)*m;
    dthetadxl=(lrkj/ln^2)*n;
    dthetadxj=(dot(rij,rkj)/lrkj^2-1)*dthetadxi-(dot(rkl,rkj)/lrkj^2)*dthetadxl;
    dthetadxk=(dot(rkl,rkj)/lrkj^2-1)*dthetadxl-(dot(rij,rkj)/lrkj^2)*dthetadxi;

    if returnSparse
        entryRange = 12*(activeIndex-1)+(1:12);
        rowIndices(entryRange,1) = i;
        columnIndices(entryRange,1) = [i1 i2 i3 i4, ...
            i1+nv i2+nv i3+nv i4+nv, ...
            i1+2*nv i2+2*nv i3+2*nv i4+2*nv]';
        values(entryRange,1) = [dthetadxi(1) dthetadxj(1) ...
            dthetadxk(1) dthetadxl(1), ...
            dthetadxi(2) dthetadxj(2) dthetadxk(2) dthetadxl(2), ...
            dthetadxi(3) dthetadxj(3) dthetadxk(3) dthetadxl(3)]';
    else
        J(i,i1)=dthetadxi(1);
        J(i,i2)=dthetadxj(1);
        J(i,i3)=dthetadxk(1);
        J(i,i4)=dthetadxl(1);
        J(i,i1+nv)=dthetadxi(2);
        J(i,i2+nv)=dthetadxj(2);
        J(i,i3+nv)=dthetadxk(2);
        J(i,i4+nv)=dthetadxl(2);
        J(i,i1+2*nv)=dthetadxi(3);
        J(i,i2+2*nv)=dthetadxj(3);
        J(i,i3+2*nv)=dthetadxk(3);
        J(i,i4+2*nv)=dthetadxl(3);
    end
end

if returnSparse
    J = sparse(rowIndices,columnIndices,values,nei,3*nv);
end
end
