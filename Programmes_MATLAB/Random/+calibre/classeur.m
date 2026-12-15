function classeur(path,B)
% Ecriture en flux. La copie de travail est fermee et verifiee avant publication.
tmp=[tempname(fileparts(path)) '.xlsx'];
sortie=java.util.zip.ZipOutputStream(java.io.BufferedOutputStream(java.io.FileOutputStream(tmp)));
fermer=onCleanup(@()sortie.close());
xml='<?xml version="1.0" encoding="UTF-8" standalone="yes"?>';
rel='http://schemas.openxmlformats.org/officeDocument/2006/relationships';
main='http://schemas.openxmlformats.org/spreadsheetml/2006/main';
base=['<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'];
debut(sortie,'_rels/.rels');
ecrire(sortie,[xml base '<Relationship Id="rId1" Type="' rel '/officeDocument" Target="xl/workbook.xml"/></Relationships>']);
type='application/vnd.openxmlformats-officedocument.spreadsheetml.';
types=[xml '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">' ...
    '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>' ...
    '<Default Extension="xml" ContentType="application/xml"/>' ...
    '<Override PartName="/xl/workbook.xml" ContentType="' type 'sheet.main+xml"/>' ...
    '<Override PartName="/xl/styles.xml" ContentType="' type 'styles+xml"/>'];
relations=[xml base '<Relationship Id="rIdStyle" Type="' rel '/styles" Target="styles.xml"/>'];
livre=[xml '<workbook xmlns="' main '" xmlns:r="' rel '"><sheets>'];
types=[types '<Override PartName="/xl/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.theme+xml"/>'];
relations=[relations '<Relationship Id="rIdTheme" Type="' rel '/theme" Target="theme/theme1.xml"/>'];
debut(sortie,'xl/theme/theme1.xml');
[~,theme]=calibre.empreinte(fullfile(fileparts(mfilename('fullpath')),'theme.xml'));
ecrire(sortie,native2unicode(theme','UTF-8'));
for s=1:size(B,1)
    st=num2str(s); target=['worksheets/sheet' st '.xml'];
    types=[types '<Override PartName="/xl/' target '" ContentType="' type 'worksheet+xml"/>']; %#ok<AGROW>
    relations=[relations '<Relationship Id="rId' st '" Type="' rel '/worksheet" Target="' target '"/>']; %#ok<AGROW>
    livre=[livre '<sheet name="' B{s,1} '" sheetId="' st '" r:id="rId' st '"/>']; %#ok<AGROW>
    debut(sortie,['xl/' target]);
    feuille(sortie,xml,main,B(s,:));
end
debut(sortie,'[Content_Types].xml'); ecrire(sortie,[types '</Types>']);
debut(sortie,'xl/workbook.xml'); ecrire(sortie,[livre '</sheets><calcPr calcMode="autoNoTable" iterate="1" iterateCount="100" iterateDelta="0.001"/></workbook>']);
debut(sortie,'xl/_rels/workbook.xml.rels'); ecrire(sortie,[relations '</Relationships>']);
debut(sortie,'xl/styles.xml');
polices='';
for k=1:4
    color={'FF18344A','FF17344D','FFFFFFFF','FF16635F'}; bold={'','<b/>','<b/>','<b/>'}; tailles=[10 14 10 10];
    polices=[polices '<font>' bold{k} '<sz val="' num2str(tailles(k)) '"/><color rgb="' color{k} '"/><name val="Helvetica Neue"/></font>']; %#ok<AGROW>
end
styles=['<styleSheet xmlns="' main '"><numFmts count="1"><numFmt numFmtId="164" formatCode="0.00000"/></numFmts>' ...
 '<fonts count="4">' polices '</fonts><fills count="4"><fill><patternFill patternType="none"/></fill>' ...
 '<fill><patternFill patternType="gray125"/></fill><fill><patternFill patternType="solid"><fgColor rgb="FF164565"/><bgColor indexed="64"/></patternFill></fill>' ...
 '<fill><patternFill patternType="solid"><fgColor rgb="FFEDF5F6"/><bgColor indexed="64"/></patternFill></fill></fills>' ...
 '<borders count="2"><border><left/><right/><top/><bottom/><diagonal/></border><border><left/><right/><top/><bottom style="thin"><color rgb="FF1A5B73"/></bottom><diagonal/></border></borders>' ...
 '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="8">'];
params=[0 0 0;1 0 0;2 2 0;3 0 0;0 3 0;0 0 164;0 3 164;3 3 0];
for i=1:size(params,1)
    styles=[styles sprintf('<xf fontId="%d" fillId="%d" numFmtId="%d" borderId="%d" xfId="0" applyBorder="1" applyNumberFormat="1" applyFill="1" applyFont="1" applyAlignment="1"><alignment vertical="center"/></xf>',params(i,:),i==2)]; %#ok<AGROW>
end
ecrire(sortie,[xml styles '</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>']);
clear fermer
test=java.util.zip.ZipFile(tmp);
ok=test.size()==size(B,1)+6; test.close(); assert(ok,'Archive incomplete');
[ok,msg]=movefile(tmp,path,'f');
if ~ok
    if isfile(tmp), delete(tmp); end
    error('calibre:verrou','Fermez le classeur puis relancez l''export. %s',msg);
end
end

function debut(z,nom)
z.putNextEntry(java.util.zip.ZipEntry(nom));
end
function ecrire(z,s)
z.write(typecast(unicode2native(s,'UTF-8'),'int8'));
end
function out=proteger(in)
out=strrep(strrep(strrep(regexprep(char(in),'[\x00-\x08\x0B\x0C\x0E-\x1F]',' '),'&','&amp;'),'<','&lt;'),'>','&gt;');
end
function feuille(z,xml,main,B)
ent=B{4}; V=B{5}; largeurs=B{6}; n=numel(ent); nr=size(V,1);
assert(n==size(V,2) && n==numel(largeurs));

letters=cell(1,n);
for j=1:n
    if j<=26, letters{j}=char(64+j); else, letters{j}=['A' char(64+j-26)]; end
end
ref=['A5:' letters{end} num2str(nr+5)];
head=[xml '<worksheet xmlns="' main '"><sheetViews><sheetView showGridLines="0" workbookViewId="0">' ...
 '<pane xSplit="1" ySplit="5" topLeftCell="B6" activePane="bottomRight" state="frozen"/></sheetView></sheetViews><cols>'];
for j=1:n
    head=[head sprintf('<col min="%d" max="%d" width="%g" style="0" customWidth="1"/>',j,j,largeurs(j))]; %#ok<AGROW>
end
head=[head sprintf('<col min="%d" max="16384" width="10" style="0"/>',n+1) '</cols><sheetData><row r="2" ht="25" customHeight="1"><c r="A2" s="1" t="inlineStr"><is><t>' proteger(B{2}) ...
 '</t></is></c></row><row r="3" ht="19" customHeight="1"><c r="A3" s="3" t="inlineStr"><is><t>' proteger(B{3}) ...
 '</t></is></c></row><row r="5" ht="14" customHeight="1">'];
for j=1:n, head=[head '<c r="' letters{j} '5" s="2" t="inlineStr"><is><t>' proteger(ent{j}) '</t></is></c>']; end %#ok<AGROW>
ecrire(z,[head '</row>']);
buffer=cell(1,n);
for k=1:nr
    ligne=sprintf('%d',k+5); pair=mod(k,2)==0;
    for j=1:n
        v=V{k,j}; coord=[letters{j} ligne];
        style=4*pair;
        if isempty(v) || (isnumeric(v) && ~isfinite(v))
            buffer{j}=sprintf('<c r="%s" s="%d"/>',coord,style);
        elseif isnumeric(v) || islogical(v)
            if v~=round(v), style=5+pair; end
            buffer{j}=sprintf('<c r="%s" s="%d"><v>%.15g</v></c>',coord,style,v);
        else
            if strcmp(v,'OPTIMAL') || strcmp(v,'EFFICACE'), style=3+4*pair; end
            buffer{j}=sprintf('<c r="%s" s="%d" t="inlineStr"><is><t>%s</t></is></c>',coord,style,proteger(v));
        end
    end
    ecrire(z,['<row r="' ligne '" ht="14" customHeight="1">' buffer{:} '</row>']);
end
tail='</sheetData>';
if nr>0 && ~strcmp(B{1},'Protocole'), tail=[tail '<autoFilter ref="' ref '"/>']; end
ecrire(z,[tail '<pageMargins left="0.3" right="0.3" top="0.5" bottom="0.5" header="0.2" footer="0.2"/>' ...
 '<pageSetup orientation="landscape"/></worksheet>']);
end
