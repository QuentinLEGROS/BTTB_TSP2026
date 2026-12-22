function dossier = initialiser_bttb
racine = fileparts(mfilename('fullpath'));
sousDossiers = {'tools','synchrosqueezedSTFT','Brevdo','FRI_lib','FSST','RD','PseudoBay','BTTB'};
for k = 1:numel(sousDossiers)
    addpath(fullfile(racine,sousDossiers{k}),'-begin');
end
noms = {'fmsin','fmlin','sigmerge','tfrgab2','m_axis','toeplitz_score_white', ...
    'toeplitz_score_wss_blind','pseudoBayToepl','pseudoBay','estim_FRI', ...
    'Nils_modeExtract','Brevdo_modeExtract','fsst_ridge_dp','calibrations_A'};
for k = 1:numel(noms)
    fichier = which(noms{k});
    assert(strncmpi(fichier,[racine filesep],length(racine)+1), ...
        'Fonction absente ou conflit de chemin pour %s : %s',noms{k},fichier);
end
dossier = fullfile(racine,'fig');
if ~isfolder(dossier), mkdir(dossier); end
end
