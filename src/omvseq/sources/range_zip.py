"""Bounded public HTTP byte-range reader for selected processed ZIP members.
The full ZIP is not claimed downloaded or SHA-verified. Member CRC, SHA, source
ETag/length and every persisted range are recorded separately.
"""
import io,json,os,pathlib,re,stat,urllib.request,zipfile
from ..storage import StorageError,atomic_json,sha256,within,is_raw_ms

class PublicRangeReader(io.RawIOBase):
    def __init__(self,store,url,total,folder,*,block=262144,network_cap=64_000_000):
        self.store=store;self.url=url;self.total=int(total);self.folder=within(store.root,folder);self.folder.mkdir(parents=True,exist_ok=True);self.block=block;self.cap=network_cap;self.position=0;self.downloaded=0;self.etag=None;self.modified=None;self.records={}
        self.manifest=self.folder/'range_manifest.json'
        if self.manifest.exists():
            m=json.loads(self.manifest.read_text())
            if (m['url'],m['total_bytes'],m['block_bytes'])!=(url,self.total,block):raise StorageError('Sparse source context mismatch')
            self.etag=m['etag'];self.modified=m['last_modified'];self.records=m['ranges'];self.downloaded=sum(x['bytes'] for x in self.records.values())
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.position
    def seek(self,offset,whence=0):
        p=offset if whence==0 else self.position+offset if whence==1 else self.total+offset if whence==2 else -1
        if p<0 or p>self.total:raise StorageError('Sparse seek outside source bounds')
        self.position=p;return p
    def _get(self,index):
        p=self.folder/f'{index:010d}.bin';key=str(index)
        if key in self.records:
            if not p.is_file() or sha256(p)!=self.records[key]['sha256']:raise StorageError('Sparse range cache checksum mismatch')
            return p.read_bytes()
        start=index*self.block;end=min(self.total-1,start+self.block-1);size=end-start+1
        if self.downloaded+size>self.cap:raise StorageError('Sparse network byte cap exceeded')
        request=urllib.request.Request(self.url,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity','User-Agent':'OMVSeq-public-processed-data/0.1'})
        with urllib.request.urlopen(request,timeout=120) as response:
            if response.status!=206:raise StorageError('Server did not honor bounded Range; refusing full archive transfer')
            if response.headers.get('Content-Range')!=f'bytes {start}-{end}/{self.total}':raise StorageError('Unexpected Content-Range or changed source length')
            tag=response.headers.get('ETag');modified=response.headers.get('Last-Modified')
            if self.etag is not None and tag!=self.etag:raise StorageError('Source ETag changed between ranges')
            if self.modified is not None and modified!=self.modified:raise StorageError('Source modification date changed between ranges')
            self.etag=tag;self.modified=modified;b=response.read(size+1)
        if len(b)!=size:raise StorageError('Short/overlong source range')
        part=p.with_suffix('.partial');part.write_bytes(b);os.replace(part,p);self.downloaded+=size;self.records[key]={'start':start,'end':end,'bytes':size,'sha256':sha256(p)}
        atomic_json(self.manifest,{'url':self.url,'total_bytes':self.total,'block_bytes':self.block,'etag':self.etag,'last_modified':self.modified,'ranges':self.records,'full_archive_downloaded':False});self.store.register(p,'public_archive_range',True);return b
    def read(self,size=-1):
        size=self.total-self.position if size is None or size<0 else min(size,self.total-self.position)
        if size>self.cap:raise StorageError('Sparse read exceeds bounded capacity')
        pieces=[];remaining=size
        while remaining:
            index=self.position//self.block;offset=self.position%self.block;b=self._get(index);take=min(remaining,len(b)-offset)
            if take<=0:raise StorageError('Invalid sparse read progress')
            pieces.append(b[offset:offset+take]);self.position+=take;remaining-=take
        return b''.join(pieces)

def acquire_protein_groups(store,url,total,folder,*,expanded_cap=100_000_000,network_cap=64_000_000,block=262144):
    folder=within(store.root,folder);folder.mkdir(parents=True,exist_ok=True);target=folder/'proteinGroups.txt'
    with store.reserve('public-processed-ZIP-range-member',expanded_cap+network_cap+2_000_000,[folder]):
        reader=PublicRangeReader(store,url,total,folder/'ranges',block=block,network_cap=network_cap)
        with zipfile.ZipFile(reader) as z:
            infos=z.infolist();members=[x for x in infos if pathlib.PurePosixPath(x.filename).name.lower()=='proteingroups.txt']
            if len(members)!=1:raise StorageError('Expected one unambiguous proteinGroups.txt member')
            m=members[0]
            if m.file_size>expanded_cap or stat.S_ISLNK(m.external_attr>>16) or is_raw_ms(m.filename):raise StorageError('Invalid, raw-MS or oversized processed member')
            part=target.with_suffix('.partial');count=0
            with z.open(m) as source,part.open('wb') as out:
                while True:
                    b=source.read(65536)
                    if not b:break
                    count+=len(b)
                    if count>expanded_cap:raise StorageError('Expanded processed member exceeds cap')
                    out.write(b)
            if count!=m.file_size:raise StorageError('ZIP member byte count mismatch')
            with part.open() as f:
                if not f.readline().startswith('Protein IDs\t'):raise StorageError('Expected MaxQuant proteinGroups header')
            if target.exists() and sha256(target)!=sha256(part):raise StorageError('Immutable processed member changed')
            os.replace(part,target)
            result={'status':'DOWNLOAD_VERIFIED','source_url':url,'source_archive_bytes':int(total),'source_etag':reader.etag,'source_last_modified':reader.modified,'member':m.filename,'member_uncompressed_bytes':count,'member_crc32_verified':f'{m.CRC:08x}','path':str(target),'sha256':sha256(target),'network_bytes_cached':reader.downloaded,'range_manifest':str(reader.manifest),'range_manifest_sha256':sha256(reader.manifest),'full_archive_downloaded':False,'full_archive_sha256':None,'archive_member_names':[x.filename for x in infos]}
        atomic_json(folder/'member_provenance.json',result);store.register(target,'processed_table',True);return result
