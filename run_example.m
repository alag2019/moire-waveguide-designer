% Silicon moire waveguide (period 0.3 um, R = 41) against a single-period one.
clear; close all; p = struct('w',0.5,'A',0.3,'R',41,'e1',0.02,'e2',0.02,'ncell',2,'Lext',2); s = moire_waveguide(p);
tab = [0.3 2.069; 0.4 2.336; 0.5 2.4925; 0.6 2.593; 0.7 2.662]; lam = linspace(1.40,1.62,3000);       % index table: channel-waveguide-mode-solver
[~,T] = reflection(s,tab,3.91,1.55,lam); q = p; q.e1 = 0.04; q.e2 = 0; u = moire_waveguide(q); [~,T1] = reflection(u,tab,3.91,1.55,lam);
figure('Color','w','Position',[100 100 950 380]); subplot(2,1,1); plot(s.poly(:,1),s.poly(:,2),'Color',[0.1 0.3 0.7]); xlabel('x (\mum)'); ylabel('y (\mum)'); title('moire waveguide');
subplot(2,1,2); plot(lam,T1,lam,T,'LineWidth',1.1); grid on; legend('single period','moire','Location','best'); xlabel('wavelength (\mum)'); ylabel('transmission (estimate)'); saveas(gcf,'example.png');
write_gds('moire_waveguide.gds','MOIRE',{s.poly},1); export_lsf('moire_waveguide.lsf',s,struct('height',0.22,'ncore',3.476,'nclad',1.444,'lam0',1.5,'dlam',0.3,'pol','TE','time',8000));
fprintf('files written, device length %.1f um, width %.3f - %.3f um\n',s.L,min(s.width),max(s.width));
