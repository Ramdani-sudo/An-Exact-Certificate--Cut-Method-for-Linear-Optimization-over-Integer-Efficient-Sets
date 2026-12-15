function D=charger(base,limite)
% Charger les instances fixees a l'avance. Aucune substitution selon les temps.
rep=fullfile(base,'donnees'); f=fullfile(rep,'instances_calibrees.mat');
m=fullfile(rep,'engagement.json');
assert(isfile(m) && isfile(f),'Donnees absentes. Extraire toute l archive.');
e=jsondecode(fileread(m));
assert(strcmp(e.plan,calibre.empreinte(f)) && ...
    strcmp(e.csv,calibre.empreinte(fullfile(rep,'plan_calibre.csv'))),'Plan modifie.');
for nom=fieldnames(e.sources)'
    assert(strcmp(e.sources.(nom{1}),calibre.empreinte(fullfile(base,'+calibre',[nom{1} '.m']))),...
        'La generation a change. Verifier le fichier %s.',nom{1});
end
s=load(f,'D'); D=s.D;
assert(D.seed==e.seed && ~D.pilote && D.nr==10 && height(D.T)==1440 && numel(D.P)==360);
assert(strcmp(calibre.empreinte(fullfile(base,'alger_modele.json')),...
    '728203263d12a054057a9b469bc6e819256945c1f673b5ecdd49f7ba2f31b4d1'));
assert(numel(unique(D.T.problem_sha256))==360 && all(D.T.cardinal>=1000) && ...
    all(D.T.cardinal<=D.T.maximum) && all(D.T.maximum<=1e6) && all(D.T.conflit>0));
for i=1:360
    k=(i-1)*4+(1:4); P=D.P{i};
    assert(all(D.index(k)==i) && all(D.T.problem_sha256(k)==calibre.signature(P)) && ...
        isequal(sort(D.T.method(k))',sort(D.names)) && all(P.u>=2) && ...
        all(P.A(1,:)>=20) && P.b(1)<20*(D.T.K(k(1))+1));
end
D.limite=limite;
end
