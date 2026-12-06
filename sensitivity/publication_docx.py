"""Editable Word tables using standard-library OOXML; no image-based tables."""
import json, sys, zipfile
from xml.sax.saxutils import escape
from pathlib import Path
d=json.loads(Path(sys.argv[1]).read_text())
def p(t,bold=False):
    return '<w:p><w:r><w:rPr><w:sz w:val="18"/>'+('<w:b/>' if bold else '')+'</w:rPr><w:t xml:space="preserve">'+escape(str(t))+'</w:t></w:r></w:p>'
cols=d['columns']; width=int(14000/max(1,len(cols)))
def row(values,header=False):
    return '<w:tr>'+('<w:trPr><w:tblHeader/></w:trPr>' if header else '')+''.join('<w:tc><w:tcPr><w:tcW w:w="'+str(width)+'" w:type="dxa"/></w:tcPr>'+p(v,header)+'</w:tc>' for v in values)+'</w:tr>'
table='<w:tbl><w:tblPr><w:tblW w:w="0" w:type="auto"/><w:tblBorders><w:top w:val="single" w:sz="8"/><w:bottom w:val="single" w:sz="8"/><w:insideH w:val="single" w:sz="3"/></w:tblBorders></w:tblPr><w:tblGrid>'+''.join('<w:gridCol w:w="'+str(width)+'"/>' for _ in cols)+'</w:tblGrid>'+row(cols,True)+''.join(row(r) for r in d['rows'])+'</w:tbl>'
section='<w:sectPr><w:pgSz w:w="16838" w:h="11906" w:orient="landscape"/><w:pgMar w:top="720" w:right="720" w:bottom="720" w:left="720"/></w:sectPr>'
document='<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>'+p(d['title'],True)+p(d['caption'])+table+section+'</w:body></w:document>'
with zipfile.ZipFile(sys.argv[2],'w',zipfile.ZIP_DEFLATED) as z:
    z.writestr('[Content_Types].xml','<?xml version="1.0"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/></Types>')
    z.writestr('_rels/.rels','<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/></Relationships>')
    z.writestr('word/document.xml',document)
