function Illustrations
% Figures 2, 3, 4 et 8. Aucun calcul Monte Carlo.
dossier = initialiser_bttb;
N = 500;
M = 1000;
L = 10;
Wt = 5;
for numero = [2 3]
    rng(0,'twister');
    x0 = fmsin(N,0.15,0.35,320,1,0.3,+1);
    if numero == 3
        x0 = x0+fmlin(N,0.45,0.15);
    end
    x0 = x0/sum(x0);
    propre = abs(tfrgab2(x0,M,L)).^2;
    w = (randn(N,1)+1i*randn(N,1))/sqrt(2);
    [W,noms] = calibrations_A(N,M,L);
    niveaux = [-50 0];
    for i = 1:2
        x = sigmerge(x0,w,niveaux(i));
        verifier_snr(x,x0,niveaux(i));
        S{i} = abs(tfrgab2(x,M,L)).^2;
    end
    for k = 1:4
        fprintf('Figure %d, calibration %s\n',numero,noms{k});
        fig = figure('Color','w','Position',[60 60 1180 760]);
        for i = 1:2
            score = toeplitz_score_white(S{i},Wt,W{k});
            assert(all(isfinite(score(:))));
            panneau(2,3*i-2,propre,'Clean spectrogram');
            panneau(2,3*i-1,S{i},sprintf('Noisy spectrogram (%d dB)',niveaux(i)));
            panneau(2,3*i,score,'Detector A');
        end
        enregistrer(fig,dossier,numero,noms{k});
    end
end
Figure04;
% Figure 8. Memes signaux et limites de couleur que dans Fig10.m.
rng(0,'twister');
M = 500;
x0 = fmsin(N,0.05,0.15,120,1,0.05,+1)+fmlin(N,0.20,0.30) ...
    +fmsin(N,0.30,0.49,320,1,0.30,+1);
[W,noms] = calibrations_A(N,M,L);
w = (randn(N,1)+1i*randn(N,1))/sqrt(2);
niveaux = [-30 20];
for i = 1:2
    x = sigmerge(x0,w,niveaux(i));
    verifier_snr(x,x0,niveaux(i));
    S{i} = abs(tfrgab2(x,M,L)).^2;
end
for k = 1:4
    fprintf('Figure 8, calibration %s\n',noms{k});
    fig = figure('Color','w','Position',[60 60 980 470]);
    for i = 1:2
        score = toeplitz_score_white(S{i},Wt,W{k});
        assert(all(isfinite(score(:))));
        panneau(1,i,score,sprintf('Detector A (%+d dB)',niveaux(i)));
        visible = score(1:M/2,:);
        caxis([0 prctile(visible(:),99.5)]);
        colorbar
    end
    enregistrer(fig,dossier,8,noms{k});
end
fprintf('Illustrations terminees dans %s\n',dossier);
end

function panneau(lignes,position,A,titre)
M = size(A,1);
subplot(lignes,lignes+1,position);
imagesc(1:size(A,2),(0:M/2-1)/M,A(1:M/2,:));
axis xy
axis square
xlabel('Time (frames)');
ylabel('Normalized frequency');
title(titre);
set(gca,'FontSize',12);
end

function enregistrer(fig,dossier,numero,nom)
fichier = sprintf('Fig%d_%s.png',numero,nom);
exporter_bttb(fig,fullfile(dossier,fichier));
close(fig);
end
