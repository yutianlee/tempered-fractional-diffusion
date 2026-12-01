clear
format long


N = 2^12;
J = 16;

tic
% upwind
%  [Vb1] = Bermudan1d(J,N);
%  [Vb2] = Bermudan1d(2*J,N);
% [Vb3] = Bermudan1d(4*J,N);


%CFD
 [Vb1] = Bermudan1d_char(J,N);
 [Vb2] = Bermudan1d_char(2*J,N);
%[Vb3] = Bermudan1d_char(4*J,N);



%Va = 2*Vb2-Vb1;
Va = (4*Vb2-Vb1)/3;
%Va = 4*Vb3 - 4*Vb2 + Vb1;
toc
% xL = -1.0;
% xR = 1.0;
% h = (xR-xL)/N;


va = Va(N/2)

%load va1
%load va2
%load va3
varef = 0.10829098; % alpha=1.8
%varef = 0.04834191; % alpha=1.5



error = abs(va/varef-1);
fprintf('error=%e\n',error)
