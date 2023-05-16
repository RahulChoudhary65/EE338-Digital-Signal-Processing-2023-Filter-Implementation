 Gp = 0.85; Gs = 0.15; % filter specifications
Wp=1;
Ws=1.1155681386148188;
ep = sqrt(1/Gp^2 - 1); 
es = sqrt(1/Gs^2 - 1); 
k = Wp/Ws; 
k1 = ep/es; 
[K,Kp] = ellipk(k); 
[K1,K1p] = ellipk(k1);
Nexact = (K1p/K1)/(Kp/K); N = ceil(Nexact);
L = floor(N/2); r = mod(N,2); j = (1:L)'; 
u = (2*j-1)/N; zeta_i = cde(u,k);
za = Wp * 1i/(k*zeta_i); 
v0 = -1i*asne(1i/ep, k1)/N; 
pa = Wp * 1i*cde(u-1i*v0, k); 
pa0 = Wp * 1i*sne(1i*v0, k);
disp(v0)
disp(za)
disp(pa0)
disp(pa)