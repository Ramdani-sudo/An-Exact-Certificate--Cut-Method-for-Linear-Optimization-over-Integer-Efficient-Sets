function preparer_30()
base=fileparts(mfilename('fullpath')); rep=fullfile(base,'plan30');
if ~isfolder(rep),mkdir(rep);end
assert(~isfile(fullfile(rep,'fixe.json')),'Le plan est deja cree.');
ancien=calibre.charger(base,300);
D=calibre.plan30(base,30,300,false);
assert(isequal(ancien.T,D.T(1:1440,:)) && isequal(ancien.P,D.P(1:360)));
assert(numel(unique(D.T.problem_sha256))==1080 && height(D.T)==4320);
assert(all(accumarray(D.T.group,1)==120) && all(accumarray(D.T.sub,1)<=4));
f=fullfile(rep,'instances.mat');g=fullfile(rep,'plan.csv');
save(f,'D','-v7');writetable(D.T,g);
e=struct('seed',D.seed,'empreinte_mat',calibre.empreinte(f),'empreinte_csv',calibre.empreinte(g),...
    'anciennes',360,'nouvelles',720,'unicite',numel(unique(D.T.problem_sha256)),'heure',datestr(now,31));
id=fopen(fullfile(rep,'fixe.json'),'w');fprintf(id,'%s\n',jsonencode(e));fclose(id);
disp(e)
end
