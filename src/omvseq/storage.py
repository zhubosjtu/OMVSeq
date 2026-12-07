"""Conservative, transactional project storage accounting (decimal bytes)."""
from __future__ import annotations
import contextlib, hashlib, json, os, pathlib, shutil, signal, sqlite3, stat, subprocess, tarfile, time, urllib.request, uuid, zipfile
HARD = 3_000_000_000_000
ADMISSION = 2_400_000_000_000
class StorageError(RuntimeError): pass

def is_raw_ms(url,role=None,category=None):
    from urllib.parse import urlparse
    return role in ['raw_ms','RAW'] or str(category).upper()=='RAW' or urlparse(str(url)).path.lower().endswith(('.raw','.wiff','.wiff.scan','.mzml','.mzxml','.raw.gz','.mzml.gz','.mzxml.gz','.d','.baf'))

def within(root, path):
    root = pathlib.Path(root).resolve()
    path = pathlib.Path(path)
    if not path.is_absolute(): path = root / path
    resolved = path.resolve()
    if not resolved.is_relative_to(root): raise StorageError(f'Path outside project: {path}')
    return resolved

def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()

def atomic_json(path, obj):
    path = pathlib.Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f'.{os.getpid()}.partial')
    with open(temp, 'w') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, default=str, allow_nan=False)
        f.flush(); os.fsync(f.fileno())
    os.replace(temp, path)

def measure(root):
    logical = allocated = conservative = count = 0
    stack = [pathlib.Path(root)]
    while stack:
        p = stack.pop()
        try: s = p.lstat()
        except FileNotFoundError: continue
        logical += s.st_size; allocated += s.st_blocks*512
        conservative += max(s.st_size, s.st_blocks*512); count += 1
        if stat.S_ISDIR(s.st_mode):
            try: stack.extend(pathlib.Path(e.path) for e in os.scandir(p))
            except FileNotFoundError: pass
    return dict(logical_bytes=logical, allocated_bytes=allocated, conservative_bytes=conservative, entries=count)

class Storage:
    def __init__(self, root, *, admission=ADMISSION, hard=HARD, min_free=100_000_000_000):
        self.root = pathlib.Path(root).resolve()
        self.account_root = self.root.parent if self.root.name == 'omvseq' else self.root
        self.admission = min(int(admission), ADMISSION); self.hard = min(int(hard), HARD); self.min_free = int(min_free)
        self.db = self.root / 'state/storage.sqlite'; self.db.parent.mkdir(parents=True, exist_ok=True)
        with self.connect() as c:
            c.executescript('''CREATE TABLE IF NOT EXISTS jobs(
            job_id TEXT PRIMARY KEY, stage TEXT, owner_pid INTEGER, pgid INTEGER, status TEXT,
            reserved_peak_bytes INTEGER, temporary_paths TEXT, started_at REAL, heartbeat_at REAL,
            baseline_bytes INTEGER, actual_bytes INTEGER, reason TEXT);
            CREATE TABLE IF NOT EXISTS audits(at REAL, logical INTEGER, allocated INTEGER, used INTEGER, free INTEGER);
            CREATE TABLE IF NOT EXISTS objects(path TEXT PRIMARY KEY, sha256 TEXT, role TEXT, protected INTEGER DEFAULT 1, dependencies TEXT);
            CREATE TABLE IF NOT EXISTS gc_log(at REAL, path TEXT, reason TEXT);''')
    def connect(self):
        c = sqlite3.connect(self.db, timeout=120); c.execute('PRAGMA busy_timeout=120000'); return c
    def status(self):
        m = measure(self.account_root); free = shutil.disk_usage(self.root).free
        with self.connect() as c:
            rows = c.execute("SELECT job_id,stage,owner_pid,reserved_peak_bytes,heartbeat_at FROM jobs WHERE status='ACTIVE'").fetchall()
            c.execute('INSERT INTO audits VALUES(?,?,?,?,?)', (time.time(),m['logical_bytes'],m['allocated_bytes'],m['conservative_bytes'],free))
            peak = c.execute('SELECT MAX(used) FROM audits').fetchone()[0]
        return dict(**m, free_bytes=free, measured_peak_bytes=peak, hard_limit_bytes=self.hard, admission_limit_bytes=self.admission, active_jobs=rows, hard_quota_available=False, accounting_root=str(self.account_root))
    @contextlib.contextmanager
    def reserve(self, stage, peak, paths=()):
        peak=int(peak)
        if peak <= 0: raise StorageError('Reservation must be positive')
        job=uuid.uuid4().hex
        checked=[str(within(self.root,p)) for p in paths]
        owned=[]
        for p in sorted((pathlib.Path(x) for x in checked),key=lambda p:len(p.parts)):
            if not any(p.is_relative_to(parent) for parent in owned): owned.append(p)
        def owned_bytes(): return sum(measure(p)['conservative_bytes'] for p in owned)
        owned_baseline=owned_bytes()
        with self.connect() as c:
            c.execute('BEGIN IMMEDIATE')
            m=measure(self.account_root); used=m['conservative_bytes']; free=shutil.disk_usage(self.root).free
            pending=c.execute("SELECT COALESCE(SUM(reserved_peak_bytes),0) FROM jobs WHERE status='ACTIVE'").fetchone()[0]
            if used+pending+peak>self.admission: raise StorageError(f'Admission denied: {used}+{pending}+{peak}>{self.admission}')
            if free-pending-peak<self.min_free: raise StorageError('Filesystem headroom insufficient')
            c.execute('INSERT INTO jobs VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',(job,stage,os.getpid(),None,'ACTIVE',peak,json.dumps(checked),time.time(),time.time(),used,0,None))
        try:
            yield job
            used_now=measure(self.account_root)['conservative_bytes']
            actual_growth=max(0,owned_bytes()-owned_baseline)
            if actual_growth>peak: raise StorageError(f'Owned job outputs exceeded reservation: {actual_growth}>{peak}')
        except BaseException as e:
            with self.connect() as c: c.execute("UPDATE jobs SET status='FAILED',heartbeat_at=?,reason=?,actual_bytes=? WHERE job_id=?",(time.time(),str(e),max(0,owned_bytes()-owned_baseline),job))
            raise
        else:
            with self.connect() as c: c.execute("UPDATE jobs SET status='SUCCEEDED',heartbeat_at=?,actual_bytes=? WHERE job_id=?",(time.time(),actual_growth,job))
    def heartbeat(self, job, pgid=None):
        with self.connect() as c: c.execute('UPDATE jobs SET heartbeat_at=?,pgid=COALESCE(?,pgid) WHERE job_id=?',(time.time(),pgid,job))
    def recover(self):
        recovered=[]
        with self.connect() as c:
            c.execute('BEGIN IMMEDIATE')
            for job,pid,pgid in c.execute("SELECT job_id,owner_pid,pgid FROM jobs WHERE status='ACTIVE'").fetchall():
                alive=False
                for p in [pid,pgid]:
                    if not p: continue
                    try: os.kill(p if p==pid else -p,0); alive=True
                    except ProcessLookupError: pass
                    except PermissionError: alive=True
                if not alive:
                    c.execute("UPDATE jobs SET status='INTERRUPTED',reason='Owner and process group no longer exist' WHERE job_id=?",(job,)); recovered.append(job)
        return recovered
    def run(self, command, *, stage, peak, log, timeout=3600, env=None):
        log=within(self.root,log); log.parent.mkdir(parents=True,exist_ok=True)
        if log.exists() and log.stat().st_size:
            history=self.root/'reports/log_history';history.mkdir(parents=True,exist_ok=True);archived=history/(log.name+'.'+str(time.time_ns()))
            old_hash=sha256(log);log.rename(archived);atomic_json(archived.with_name(archived.name+'.receipt.json'),dict(original_path=str(log.relative_to(self.root)),archived_path=str(archived.relative_to(self.root)),sha256=old_hash,reason='Preserve actual previous attempt before resuming a bounded command'))
        with self.reserve(stage,peak,[log]) as job:
            baseline=measure(self.account_root)['conservative_bytes']; start=time.monotonic()
            with open(log,'wb') as out:
                p=subprocess.Popen(command,cwd=self.root,stdout=out,stderr=subprocess.STDOUT,env=env or os.environ.copy(),start_new_session=True)
                self.heartbeat(job,p.pid)
                try:
                    while p.poll() is None:
                        time.sleep(1)
                        if log.stat().st_size>100_000_000: raise StorageError('Log cap exceeded')
                        if time.monotonic()-start>timeout: raise TimeoutError(f'Command timed out after {timeout}s')
                        m=measure(self.account_root); free=shutil.disk_usage(self.root).free
                        with self.connect() as c: pending=c.execute("SELECT COALESCE(SUM(reserved_peak_bytes),0) FROM jobs WHERE status='ACTIVE'").fetchone()[0]
                        if m['conservative_bytes']-baseline>peak or m['conservative_bytes']+pending>self.admission or free<self.min_free: raise StorageError('Storage supervisor stopped process group')
                        self.heartbeat(job,p.pid)
                    if p.returncode: raise RuntimeError(f'Command exit {p.returncode}: {command}; log={log}')
                except BaseException:
                    try: os.killpg(p.pid,signal.SIGTERM); p.wait(timeout=10)
                    except ProcessLookupError: pass
                    except subprocess.TimeoutExpired: os.killpg(p.pid,signal.SIGKILL); p.wait()
                    raise
        return {'command':command,'elapsed_seconds':time.monotonic()-start,'log':str(log)}
    def register(self,path,role,protected=True,dependencies=()):
        path=within(self.root,path)
        with self.connect() as c: c.execute('INSERT OR REPLACE INTO objects VALUES(?,?,?,?,?)',(str(path),sha256(path),role,int(protected),json.dumps(list(dependencies))))
    def gc(self, dry_run=True):
        result=[]
        with self.connect() as c:
            active=c.execute("SELECT temporary_paths FROM jobs WHERE status='ACTIVE'").fetchall()
            held={p for row in active for p in json.loads(row[0])}
            rows=c.execute('SELECT path,sha256,role,dependencies FROM objects WHERE protected=0').fetchall()
            referenced={p for (deps,) in c.execute('SELECT dependencies FROM objects') for p in json.loads(deps)}
            for path,h,role,deps in rows:
                p=within(self.root,path)
                if any(x in p.relative_to(self.root).parts for x in ['external_private','release']): continue
                if str(p) in held or str(p) in referenced or not p.is_file() or p.is_symlink(): continue
                if sha256(p)!=h: continue
                result.append({'path':str(p),'role':role,'sha256':h,'bytes':p.stat().st_size})
            atomic_json(self.root/'state/gc_manifest.json',result)
            if not dry_run:
                for row in result:
                    p=within(self.root,row['path'])
                    if sha256(p)!=row['sha256']: raise StorageError('GC manifest changed')
                    p.unlink(); c.execute('DELETE FROM objects WHERE path=?',(str(p),)); c.execute('INSERT INTO gc_log VALUES(?,?,?)',(time.time(),str(p),'manifest-owned unreferenced cache'))
        return result

def download(store, url, dest, *, limit=50_000_000, expected_sha256=None, role='processed_table'):
    from urllib.parse import urlparse
    if is_raw_ms(url,role): raise StorageError('Raw mass spectrometry download forbidden')
    dest=within(store.root,dest)
    if dest.exists() and expected_sha256 and sha256(dest)==expected_sha256: return {'path':str(dest),'bytes':dest.stat().st_size,'sha256':expected_sha256,'cached':True}
    dest.parent.mkdir(parents=True,exist_ok=True); part=dest.with_name(dest.name+'.partial')
    with store.reserve('download',limit+1_000_000,[part,dest]) as job:
        req=urllib.request.Request(url,headers={'User-Agent':'OMVSeq/0.1 public research','Accept-Encoding':'identity'})
        with urllib.request.urlopen(req,timeout=120) as r, open(part,'wb') as f:
            declared=int(r.headers.get('Content-Length','0'))
            if declared>limit: raise StorageError(f'Content-Length {declared} exceeds cap {limit}')
            n=0
            while True:
                b=r.read(min(64*1024,limit-n+1))
                if not b: break
                n+=len(b)
                if n>limit: raise StorageError('Streaming byte limit exceeded')
                f.write(b)
                store.heartbeat(job)
            f.flush(); os.fsync(f.fileno()); resolved=r.geturl(); headers=dict(r.headers)
        h=sha256(part)
        if expected_sha256 and h!=expected_sha256: raise StorageError('SHA256 mismatch')
        if not n: raise StorageError('Empty asset')
        suffix=dest.suffix.lower()
        if suffix in ['.zip','.xlsx','.whl']:
            if not zipfile.is_zipfile(part): raise StorageError('Response is not the expected ZIP/OOXML/wheel format')
            with zipfile.ZipFile(part) as z:
                if not z.infolist(): raise StorageError('Empty archive')
                if suffix=='.xlsx' and 'xl/workbook.xml' not in z.namelist(): raise StorageError('ZIP is not an Excel workbook')
        elif suffix=='.json':
            try: json.loads(part.read_text(encoding='utf-8-sig'))
            except (ValueError,UnicodeError) as e: raise StorageError('Invalid JSON response') from e
        elif suffix=='.xml':
            import xml.etree.ElementTree as ET
            try: parsed=ET.parse(part).getroot()
            except ET.ParseError as e: raise StorageError('Invalid XML response') from e
            if 'error' in parsed.tag.lower(): raise StorageError('API returned an XML error document')
        elif suffix in ['.fasta','.faa']:
            with part.open() as f:
                if not f.readline().startswith('>') or not f.readline().strip(): raise StorageError('Invalid/empty FASTA response')
        elif suffix in ['.tsv','.txt'] and role in ['reference_proteome','processed_table']:
            with part.open() as f:
                if '\t' not in f.readline() or not f.readline().strip(): raise StorageError('Expected nonempty tabular records; header-only file is not an acquired dataset')
        if dest.exists() and sha256(dest)!=h:
            with store.connect() as db: previous=db.execute('SELECT protected FROM objects WHERE path=?',(str(dest),)).fetchone()
            if previous and previous[0]: raise StorageError('Registered source changed; preserve it and acquire the new version at a new path')
        os.replace(part,dest)
    store.register(dest,role)
    return dict(path=str(dest),bytes=n,sha256=h,resolved_url=resolved,headers=headers,cached=False)

def extract(store, archive, dest, *, limit):
    archive=within(store.root,archive); dest=within(store.root,dest)
    def check(name):
        p=within(dest,name)
        if pathlib.PurePosixPath(name).is_absolute(): raise StorageError('Absolute archive path')
        return p
    with store.reserve('extract',limit+1_000_000,[dest]):
        if zipfile.is_zipfile(archive):
            with zipfile.ZipFile(archive) as z:
                infos=z.infolist()
                if sum(i.file_size for i in infos)>limit: raise StorageError('Archive exceeds expanded byte cap')
                for i in infos:
                    check(i.filename)
                    if stat.S_ISLNK(i.external_attr>>16): raise StorageError('Archive symlink rejected')
                for i in infos:
                    target=check(i.filename)
                    if i.is_dir(): target.mkdir(parents=True,exist_ok=True); continue
                    target.parent.mkdir(parents=True,exist_ok=True)
                    with z.open(i) as src, open(target,'wb') as out: shutil.copyfileobj(src,out,1024*1024)
                    target.chmod(0o755 if (i.external_attr>>16)&0o111 else 0o644)
        else:
            with tarfile.open(archive) as t:
                members=t.getmembers()
                if sum(m.size for m in members)>limit: raise StorageError('Archive exceeds expanded byte cap')
                for m in members:
                    check(m.name)
                    if not (m.isfile() or m.isdir()): raise StorageError('Non-regular archive member rejected')
                for m in members:
                    target=check(m.name)
                    if m.isdir(): target.mkdir(parents=True,exist_ok=True); continue
                    target.parent.mkdir(parents=True,exist_ok=True)
                    with t.extractfile(m) as src, open(target,'wb') as out: shutil.copyfileobj(src,out,1024*1024)
                    target.chmod(0o755 if m.mode&0o111 else 0o644)
