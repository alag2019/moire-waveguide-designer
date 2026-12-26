p = struct('w',0.5,'A',0.3,'R',11,'e1',0.03,'e2',0.02,'ncell',3,'Lext',1); s = moire_waveguide(p); n = 11*24;
assert(max(abs(s.width(1:n)-s.width(n+1:2*n))) < 1e-12,'supercell period'); assert(abs(polyarea(s.poly(:,1),s.poly(:,2))-(trapz(s.x,s.width)+2*1*0.5)) < 1e-9,'area');
% shallow single grating with a linear index table: coupled-mode theory R = tanh^2(pi*dn*L/lamB)
tab = [0.1 2.1; 1 3]; q = struct('w',0.5,'A',0.3,'R',50,'e1',0.002,'e2',0,'ncell',3,'Lext',1); u = moire_waveguide(q); nb = 2.5; lb = 2*nb*0.3;
lam = linspace(lb*0.99,lb*1.01,2001); [R,T] = reflection(u,tab,nb,lb,lam); assert(max(abs(R+T-1)) < 1e-9,'energy'); [m,i] = max(R);
assert(abs(lam(i)/lb-1) < 5e-4,'Bragg wavelength'); assert(abs(m-tanh(pi*0.004*u.L/lb)^2) < 5e-3,'coupled-mode reflectivity %g',m);
f = [tempname '.lsf']; export_lsf(f,s,struct('height',0.22,'ncore',3.4,'nclad',1.45,'lam0',1.5,'dlam',0.2,'pol','TE','time',2000)); t = fileread(f); delete(f);
assert(contains(t,'addpoly') && count(t,'(') == count(t,')') && count(t,'"')/2 == floor(count(t,'"')/2),'script text');
disp('PASS moire-waveguide-designer');
