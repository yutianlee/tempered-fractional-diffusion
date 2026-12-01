function [v0] = Euro_fft()
%% European option value via fft
format long e
global  T
global h Nref

tic;

%v0 = zeros(15,1);

%for n = 24:24
n = 23;
Nref = 2^n;
N = Nref;

h2 = 2*pi/(N+1);
h = sqrt(h2);

k_vec = 0:N;
nodes = h*k_vec;
L = N*h/2;
x = nodes - L;
u = x;

v = payoff(u);

f = G1new(x,T); 

%sum(f)*h*exp(0.1)

expnodes = exp(1i*L*nodes);
fv = expnodes.*fft(expnodes.*f).*fft(expnodes.*v);

Ve = exp(-1i*L^2)*exp(-1i*L*nodes).*ifft(fv)*N*h^3/2/pi;
Ve = real(Ve);
v0 = interp1(x,Ve,0)

toc;
%end

%load v_euro_1
%load v_euro_3
%load v_euro_5
%load v_euro_7
%load v_euro_8
% load v_euro_9
% err = abs(v0/v0ref-1.0)


end


function [y] = payoff(x)
global K
y = max(K - exp(x),0); 
end