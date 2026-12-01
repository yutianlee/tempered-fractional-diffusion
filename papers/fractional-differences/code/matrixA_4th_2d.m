function [Ax, Ay, Bm, Bn] = matrixA_4th_2d(N,M)
%--------------------------------------------
% matrix A of 1-D Crank-Nicolson
format long

%%%%%%%%%%%%%%%% model parameters %%%%%%%%%%%%%%%%
global alpha1 alpha2 pp1 pp2 
global r h1 h2 G1 G2 M1 M2

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
hG1 = h1*G1;
hG2 = h2*G2;
%ehG = exp(hG);
hM1 = h1*M1;
hM2 = h2*M2;
%ehM = exp(hM);

% set p = [1,0,-2,2]; 
p1 = 1;
p2 = 0;
p3 = -1;
p4 = 2;
% pb1 = 1;
% pb2 = 0;
% pb3 = -1;
% pb4 = 2;

[gxp_p1, gxn_p1, gxp_p2, gxn_p2, gxp_p3, gxn_p3, gxp_p4, gxn_p4, gyp_p1, gyn_p1, gyp_p2, gyn_p2, gyp_p3, gyn_p3, gyp_p4, gyn_p4] = deal(zeros(1,N+1));

pmax = max([p1,p2,p3,p4,1]);


%%%%%%%%%%%%%%%%%
wx = zeros(1,N+pmax); % w
qx = wx;

wx(1) = 1; % w_0
qx(1) = 1.5^alpha1; % q_0
gxp_p1(1) = qx(1)*exp(p1*hG1); % gx_{+,p1;0}
gxn_p1(1) = qx(1)*exp(p1*hM1);   % gx_{-,p1;0}
gxp_p2(1) = qx(1)*exp(p2*hG1); % gx_{+,p2;0}
gxn_p2(1) = qx(1)*exp(p2*hM1);   % gx_{-,p2;0}
gxp_p3(1) = qx(1)*exp(p3*hG1);   % gx_{+,p3;0}
gxn_p3(1) = qx(1)*exp(p3*hM1);   % gx_{-,p3;0}
gxp_p4(1) = qx(1)*exp(p4*hG1); % gx_{+,p4;0}
gxn_p4(1) = qx(1)*exp(p4*hM1);   % gx_{-,p4;0}

for j = 2:N+pmax
    wx(j) = (1-(1+alpha1)/(j-1))*wx(j-1); % w_{j-1}
    sumtemp = 0;
    for i = 0:j-1
        sumtemp = sumtemp+3^(-i)*wx(i+1)*wx(j-i);
    end
    qx(j) = (1.5^alpha1)*sumtemp; % q_{j-1}
    gxp_p1(j) = qx(j)*exp((1+p1-j)*hG1); % gx_{+,p1;j-1}
    gxn_p1(j) = qx(j)*exp((1+p1-j)*hM1); % gx_{-,p1;j-1}
    gxp_p2(j) = qx(j)*exp((1+p2-j)*hG1); % gx_{+,p2;j-1}
    gxn_p2(j) = qx(j)*exp((1+p2-j)*hM1); % gx_{-,p2;j-1}
    gxp_p3(j) = qx(j)*exp((1+p3-j)*hG1); % gx_{+,p3;j-1}
    gxn_p3(j) = qx(j)*exp((1+p3-j)*hM1); % gx_{-,p3;j-1}
    gxp_p4(j) = qx(j)*exp((1+p4-j)*hG1); % gx_{+,p4;j-1}
    gxn_p4(j) = qx(j)*exp((1+p4-j)*hM1); % gx_{-,p4;j-1}
end

%%%%%%%%%%%%%%%%%
wy = zeros(1,M+pmax); % w
qy = wy;

wy(1) = 1; % w_0
qy(1) = 1.5^alpha2; % q_0
gyp_p1(1) = qy(1)*exp(p1*hG2); % gx_{+,p1;0}
gyn_p1(1) = qy(1)*exp(p1*hM2);   % gx_{-,p1;0}
gyp_p2(1) = qy(1)*exp(p2*hG2); % gx_{+,p2;0}
gyn_p2(1) = qy(1)*exp(p2*hM2);   % gx_{-,p2;0}
gyp_p3(1) = qy(1)*exp(p3*hG2);   % gx_{+,p3;0}
gyn_p3(1) = qy(1)*exp(p3*hM2);   % gx_{-,p3;0}
gyp_p4(1) = qy(1)*exp(p4*hG2); % gx_{+,p4;0}
gyn_p4(1) = qy(1)*exp(p4*hM2);   % gx_{-,p4;0}

for j = 2:M+pmax
    wy(j) = (1-(1+alpha2)/(j-1))*wy(j-1); % w_{j-1}
    sumtemp = 0;
    for i = 0:j-1
        sumtemp = sumtemp+3^(-i)*wy(i+1)*wy(j-i);
    end
    qy(j) = (1.5^alpha2)*sumtemp; % q_{j-1}
    gyp_p1(j) = qy(j)*exp((1+p1-j)*hG2); % gy_{+,p1;j-1}
    gyn_p1(j) = qy(j)*exp((1+p1-j)*hM2); % gy_{-,p1;j-1}
    gyp_p2(j) = qy(j)*exp((1+p2-j)*hG2); % gy_{+,p2;j-1}
    gyn_p2(j) = qy(j)*exp((1+p2-j)*hM2); % gy_{-,p2;j-1}
    gyp_p3(j) = qy(j)*exp((1+p3-j)*hG2); % gy_{+,p3;j-1}
    gyn_p3(j) = qy(j)*exp((1+p3-j)*hM2); % gy_{-,p3;j-1}
    gyp_p4(j) = qy(j)*exp((1+p4-j)*hG2); % gy_{+,p4;j-1}
    gyn_p4(j) = qy(j)*exp((1+p4-j)*hM2); % gy_{-,p4;j-1}
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%lambda
sump = p1 + p2 + p3 + p4;

lambda1_1 = (-9*alpha1-4*alpha1*(sump-p1)-6*p2*p3*p4)/(6*(p1-p2)*(p1-p3)*(p1-p4));
lambda1_2 = (-9*alpha1-4*alpha1*(sump-p2)-6*p1*p3*p4)/(6*(p2-p1)*(p2-p3)*(p2-p4));
lambda1_3 = (-9*alpha1-4*alpha1*(sump-p3)-6*p1*p2*p4)/(6*(p3-p1)*(p3-p2)*(p3-p4));
lambda1_4 = (-9*alpha1-4*alpha1*(sump-p4)-6*p1*p2*p3)/(6*(p4-p1)*(p4-p2)*(p4-p3));


lambda2_1 = (-9*alpha2-4*alpha2*(sump-p1)-6*p2*p3*p4)/(6*(p1-p2)*(p1-p3)*(p1-p4));
lambda2_2 = (-9*alpha2-4*alpha2*(sump-p2)-6*p1*p3*p4)/(6*(p2-p1)*(p2-p3)*(p2-p4));
lambda2_3 = (-9*alpha2-4*alpha2*(sump-p3)-6*p1*p2*p4)/(6*(p3-p1)*(p3-p2)*(p3-p4));
lambda2_4 = (-9*alpha2-4*alpha2*(sump-p4)-6*p1*p2*p3)/(6*(p4-p1)*(p4-p2)*(p4-p3));


%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% matrix Ax
[cxp_p1,rxp_p1] = cr_shifted(p1,gxp_p1,N);
[cxn_p1,rxn_p1] = cr_shifted(p1,gxn_p1,N);
[cxp_p2,rxp_p2] = cr_shifted(p2,gxp_p2,N);
[cxn_p2,rxn_p2] = cr_shifted(p2,gxn_p2,N);
[cxp_p3,rxp_p3] = cr_shifted(p3,gxp_p3,N);
[cxn_p3,rxn_p3] = cr_shifted(p3,gxn_p3,N);
[cxp_p4,rxp_p4] = cr_shifted(p4,gxp_p4,N);
[cxn_p4,rxn_p4] = cr_shifted(p4,gxn_p4,N);
[cyp_p1,ryp_p1] = cr_shifted(p1,gyp_p1,M);
[cyn_p1,ryn_p1] = cr_shifted(p1,gyn_p1,M);
[cyp_p2,ryp_p2] = cr_shifted(p2,gyp_p2,M);
[cyn_p2,ryn_p2] = cr_shifted(p2,gyn_p2,M);
[cyp_p3,ryp_p3] = cr_shifted(p3,gyp_p3,M);
[cyn_p3,ryn_p3] = cr_shifted(p3,gyn_p3,M);
[cyp_p4,ryp_p4] = cr_shifted(p4,gyp_p4,M);
[cyn_p4,ryn_p4] = cr_shifted(p4,gyn_p4,M);

%%%%%%%%%%%%%%%%%%
Ga1 = (3/2-2*exp(-hG1)+1/2*exp(-2*hG1))^alpha1;
Ma1 = (3/2-2*exp(-hM1)+1/2*exp(-2*hM1))^alpha1;

cxp_p1(1) = cxp_p1(1)-exp(p1*hG1)*Ga1;
rxp_p1(1) = rxp_p1(1)-exp(p1*hG1)*Ga1;
cxn_p1(1) = cxn_p1(1)-exp(p1*hM1)*Ma1;
rxn_p1(1) = rxn_p1(1)-exp(p1*hM1)*Ma1;

cxp_p2(1) = cxp_p2(1)-exp(p2*hG1)*Ga1;
rxp_p2(1) = rxp_p2(1)-exp(p2*hG1)*Ga1;
cxn_p2(1) = cxn_p2(1)-exp(p2*hM1)*Ma1;
rxn_p2(1) = rxn_p2(1)-exp(p2*hM1)*Ma1;

cxp_p3(1) = cxp_p3(1)-exp(p3*hG1)*Ga1;
rxp_p3(1) = rxp_p3(1)-exp(p3*hG1)*Ga1;
cxn_p3(1) = cxn_p3(1)-exp(p3*hM1)*Ma1;
rxn_p3(1) = rxn_p3(1)-exp(p3*hM1)*Ma1;

cxp_p4(1) = cxp_p4(1)-exp(p4*hG1)*Ga1;
rxp_p4(1) = rxp_p4(1)-exp(p4*hG1)*Ga1;
cxn_p4(1) = cxn_p4(1)-exp(p4*hM1)*Ma1;
rxn_p4(1) = rxn_p4(1)-exp(p4*hM1)*Ma1;

vxc_p = lambda1_1*cxp_p1+lambda1_2*cxp_p2+lambda1_3*cxp_p3+lambda1_4*cxp_p4;
vxc_n = lambda1_1*cxn_p1+lambda1_2*cxn_p2+lambda1_3*cxn_p3+lambda1_4*cxn_p4;
vxr_p = lambda1_1*rxp_p1+lambda1_2*rxp_p2+lambda1_3*rxp_p3+lambda1_4*rxp_p4;
vxr_n = lambda1_1*rxn_p1+lambda1_2*rxn_p2+lambda1_3*rxn_p3+lambda1_4*rxn_p4;

Axp = toeplitz(vxc_p,vxr_p);
Axn = toeplitz(vxr_n,vxc_n);

Ax = pp1*(Axp+Axn) - 0.5*r*eye(N-1);

%%%%%%%%%%%%%%%%%%%%%%
%%%% matrix Ay

Ga2 = (3/2-2*exp(-hG2)+1/2*exp(-2*hG2))^alpha2;
Ma2 = (3/2-2*exp(-hM2)+1/2*exp(-2*hM2))^alpha2;

cyp_p1(1) = cyp_p1(1)-exp(p1*hG2)*Ga2;
ryp_p1(1) = ryp_p1(1)-exp(p1*hG2)*Ga2;
cyn_p1(1) = cyn_p1(1)-exp(p1*hM2)*Ma2;
ryn_p1(1) = ryn_p1(1)-exp(p1*hM2)*Ma2;

cyp_p2(1) = cyp_p2(1)-exp(p2*hG2)*Ga2;
ryp_p2(1) = ryp_p2(1)-exp(p2*hG2)*Ga2;
cyn_p2(1) = cyn_p2(1)-exp(p2*hM2)*Ma2;
ryn_p2(1) = ryn_p2(1)-exp(p2*hM2)*Ma2;

cyp_p3(1) = cyp_p3(1)-exp(p3*hG2)*Ga2;
ryp_p3(1) = ryp_p3(1)-exp(p3*hG2)*Ga2;
cyn_p3(1) = cyn_p3(1)-exp(p3*hM2)*Ma2;
ryn_p3(1) = ryn_p3(1)-exp(p3*hM2)*Ma2;

cyp_p4(1) = cyp_p4(1)-exp(p4*hG2)*Ga2;
ryp_p4(1) = ryp_p4(1)-exp(p4*hG2)*Ga2;
cyn_p4(1) = cyn_p4(1)-exp(p4*hM2)*Ma2;
ryn_p4(1) = ryn_p4(1)-exp(p4*hM2)*Ma2;

vyc_p = lambda2_1*cyp_p1+lambda2_2*cyp_p2+lambda2_3*cyp_p3+lambda2_4*cyp_p4;
vyc_n = lambda2_1*cyn_p1+lambda2_2*cyn_p2+lambda2_3*cyn_p3+lambda2_4*cyn_p4;
vyr_p = lambda2_1*ryp_p1+lambda2_2*ryp_p2+lambda2_3*ryp_p3+lambda2_4*ryp_p4;
vyr_n = lambda2_1*ryn_p1+lambda2_2*ryn_p2+lambda2_3*ryn_p3+lambda2_4*ryn_p4;

Ayp = toeplitz(vyc_p,vyr_p);
Ayn = toeplitz(vyr_n,vyc_n);
Ay = pp2*(Ayp+Ayn) - 0.5*r*eye(M-1);

%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% matrices Bm, Bn
Bm = zeros(N-1,M-1); 
Bn = zeros(M-1,N-1);

end

function [vc,vr] = cr_shifted(p,q,N)
vc = zeros(1,N-1);
vr = vc;

if (p <= 0)
    vc(1-p:N-1) = q(1:N+p-1);
    if (p == 0)
        vr(1) = q(1);
    end
else
    vc = q(1+p:N+p-1);
    vr(1:p+1) = q(p+1:-1:1);
end
    
end