function T=etude_complete(nproc,nom)
% Appel pour le plan de 36 triplets, 30 repetitions distinctes par triplet.
% Les mesures fournies sont dans mesures30. Une nouvelle execution ecrit
% ailleurs pour ne pas modifier les observations publiees.
if nargin<1, nproc=2;end
if nargin<2, nom=['essai_' datestr(now,'yyyymmdd_HHMMSS')];end
base=fileparts(mfilename('fullpath'));
assert(strcmpi(which('calibre.eccm'),fullfile(base,'+calibre','eccm.m')),'Placer MATLAB dans le dossier qui contient etude_complete.m');
if ~isfile(fullfile(base,'plan30','fixe.json')),preparer_30();end
T=lancer_30(nproc,nom);
if isempty(T),disp('Interruption demandee. Reprendre avec le meme nom de dossier.');return;end
statistiques_30(nom);
fprintf('Resultats et tests disponibles dans %s\n',fullfile(base,nom));
end
