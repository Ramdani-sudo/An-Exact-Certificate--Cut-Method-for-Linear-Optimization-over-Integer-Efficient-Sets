function [hash,raw]=empreinte(fichier)
% SHA-256 sur les octets originaux, sans conversion des fins de ligne.
fid=fopen(fichier,'rb'); assert(fid>=0,'Lecture impossible de %s',fichier);
fermer=onCleanup(@()fclose(fid));
raw=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(raw,'int8'));
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
