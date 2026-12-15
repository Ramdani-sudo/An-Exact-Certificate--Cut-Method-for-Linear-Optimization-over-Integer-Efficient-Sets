function h=signature(P)
% SHA-256 de la representation JSON du modele entier normalise.
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(unicode2native(jsonencode(P),'UTF-8'),'int8'));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
