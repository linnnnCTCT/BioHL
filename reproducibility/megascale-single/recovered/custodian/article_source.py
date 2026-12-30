"""Read only the requested SPURS supplementary XML members via public S3 byte ranges."""
import io,zipfile,pathlib,urllib.request,xml.etree.ElementTree as ET
base='https://pmc-oa-opendata.s3.amazonaws.com/PMC12830971.1/41467_2025_67609_MOESM4_ESM.xlsx'
class ReadRemote(io.RawIOBase):
    n=79020131
    def __init__(self):
        self.i=0
        self.parts={}
        tail=pathlib.Path("source/supp.tail")
        if tail.exists(): self.parts[self.n-65536]=tail.read_bytes()
    def seek(self,offset,whence=0):
        self.i=(0,self.i,self.n)[whence]+offset
        return self.i
    def tell(self):return self.i
    def read(self,n=-1):
        a=self.i
        b=min(self.n,a+n) if n>=0 else self.n
        if a>=b:return b''
        for start,part in self.parts.items():
            if start<=a and b<=start+len(part):
                self.i=b
                return part[a-start:b-start]
        z=min(self.n,max(a+16384,b))
        req=urllib.request.Request(base,headers={'Range':f'bytes={a}-{z-1}'})
        r=urllib.request.urlopen(req,timeout=40)
        assert r.status==206 and r.headers['Content-Range']==f'bytes {a}-{z-1}/{self.n}'
        body=r.read()
        assert len(body)==z-a
        self.parts[a]=body
        self.i=b
        return body[:b-a]
def member(z,name):
    p=pathlib.Path('source/spread_'+name.replace('/','_'))
    if not p.exists():p.write_bytes(z.read(name))
    return p.read_bytes()
if __name__=='__main__':
    with zipfile.ZipFile(ReadRemote()) as z:
        wb=ET.fromstring(member(z,'xl/workbook.xml'))
        print([x.attrib['name'] for x in wb.findall('.//{*}sheet')])
        print([(m.filename,m.compress_size) for m in z.infolist() if m.filename.startswith(('xl/worksheets/sheet','xl/sharedStrings'))])
def fetch_table():
    # Excel's shared strings covers unrelated sheets. Read just the header and 28 IDs.
    import zlib
    with zipfile.ZipFile(ReadRemote()) as z:
        doc=ET.fromstring(member(z,'xl/worksheets/sheet2.xml'))
        rows=doc.findall('.//{*}row')
        prefix=pathlib.Path('source/strings_prefix.xml')
        if not prefix.exists():
            with z.open('xl/sharedStrings.xml') as sf:
                xml=sf.read(8192)
            xml=xml[:xml.rfind(b'</si>')+5]+b'</sst>'
            prefix.write_bytes(xml)
        shared=[''.join(s.itertext()) for s in ET.fromstring(prefix.read_bytes()).findall('{*}si')]
        table=[[shared[int(c.findtext('{*}v'))] if c.attrib.get('t')=='s' else float(c.findtext('{*}v')) for c in r] for r in rows]
        return table
