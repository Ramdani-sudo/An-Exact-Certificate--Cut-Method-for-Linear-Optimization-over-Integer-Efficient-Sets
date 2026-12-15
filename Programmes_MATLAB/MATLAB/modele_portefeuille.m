function P=modele_portefeuille()
base=fileparts(mfilename('fullpath'));
assert(strcmpi(which('calibre.eccm'),fullfile(base,'+calibre','eccm.m')),'Changer de dossier pour eviter toute confusion de versions.');
f=fullfile(base,'alger_modele.json');
assert(strcmp(calibre.empreinte(f),'728203263d12a054057a9b469bc6e819256945c1f673b5ecdd49f7ba2f31b4d1'));
doc=jsondecode(fileread(f)); P=calibre.normaliser(doc.problem); P.casAlger=true;
end
