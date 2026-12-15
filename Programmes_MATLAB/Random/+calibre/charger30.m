function D=charger30(base)
rep=fullfile(base,'plan30'); f=fullfile(rep,'instances.mat');
e=jsondecode(fileread(fullfile(rep,'fixe.json')));
assert(strcmp(e.empreinte_mat,calibre.empreinte(f)) && strcmp(e.empreinte_csv,calibre.empreinte(fullfile(rep,'plan.csv'))));
s=load(f,'D'); D=s.D;
assert(numel(D.P)==1080 && height(D.T)==4320 && D.nr==30 && D.limite==300 && ~D.pilote);
assert(all(accumarray(D.T.group,1)==120) && numel(unique(D.T.problem_sha256))==1080);
assert(all(D.T.cardinal>=1000 & D.T.cardinal<=D.T.maximum & D.T.maximum<=1e6 & D.T.conflit>0));
for i=1:1080
    j=4*i-3:4*i;
    assert(all(D.T.problem_sha256(j)==calibre.signature(D.P{i})) && ...
           isequal(sort(D.T.method(j))',sort(D.names)) && all(D.index(j)==i));
    k=calibre.petite_capacite(D.P{i});
    % Le minimum reel de la ligne peut depasser 20 et fournir une borne plus serree.
    assert(k>=3 && k<=D.T.K(j(1)) && min(D.P{i}.A(1,:))*(k+1)>D.P{i}.b(1));
end
end
