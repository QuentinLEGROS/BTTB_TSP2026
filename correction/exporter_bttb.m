function exporter_bttb(fig,nomPNG)
% Export du meme graphique dans les deux formats avant fermeture.
[dossier,nom] = fileparts(nomPNG);
drawnow;
savefig(fig,fullfile(dossier,[nom '.fig']));
print(fig,nomPNG,'-dpng','-r300');
end
