function r=executer(P,nom,temps,delais,anterieurs)
% Aucun transfert de solution entre methodes. Cache d'audit apres la mesure.
r=calibre.methode(P,nom,temps);
if strcmp(r.status,'ERROR'), r.audit='ERREUR'; return; end
if ~isempty(r.x)
    for j=1:numel(anterieurs)
        a=anterieurs{j};
        if ~isempty(a) && isequal(a.x,r.x) && strcmp(a.audit,'EFFICACE') && a.value==r.value
            r.audit=a.audit; r.auditReuse=true; return
        end
    end
end
r=calibre.audit(P,r,delais);
end
