function ceq = KawasakiResidual(XYfree,iVertexAngle,x0,y0,nvi,ifree)
nfree = length(ifree);
x = x0;
y = y0;
x(ifree) = XYfree(1:nfree);
y(ifree) = XYfree(nfree+1:end);

ceq_residual = zeros(2*nvi,1);

for i = 1:nvi
    iv  = iVertexAngle(i,1);
    in1 = iVertexAngle(i,2);
    in2 = iVertexAngle(i,3);
    in3 = iVertexAngle(i,4);
    in4 = iVertexAngle(i,5);

    dx1 = x(in1) - x(iv);  dy1 = y(in1) - y(iv);
    dx2 = x(in2) - x(iv);  dy2 = y(in2) - y(iv);
    dx3 = x(in3) - x(iv);  dy3 = y(in3) - y(iv);
    dx4 = x(in4) - x(iv);  dy4 = y(in4) - y(iv);

    a1 = atan2(dx1*dy2 - dy1*dx2, dx1*dx2 + dy1*dy2);   % (-pi, pi]
    a2 = atan2(dx2*dy3 - dy2*dx3, dx2*dx3 + dy2*dy3);   % (-pi, pi]
    a3 = atan2(dx3*dy4 - dy3*dx4, dx3*dx4 + dy3*dy4);   % (-pi, pi]
    a4 = atan2(dx4*dy1 - dy4*dx1, dx4*dx1 + dy4*dy1);   % (-pi, pi]

    ceq_residual(2*(i-1)+1) = (a1 + a3 - pi) / pi; % Normalize by pi.
    ceq_residual(2*(i-1)+2) = (a2 + a4 - pi) / pi;

end

ceq = ceq_residual;

end

