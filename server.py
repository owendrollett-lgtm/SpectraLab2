"""Hosted research-demo HTTP server for SpectraLab; Python 3.9+, no dependencies."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit, parse_qs, urlencode
from urllib.request import Request, urlopen
from urllib.error import HTTPError
import re, json, base64, math, os, threading, time
from collections import deque
BASE = 'https://massbank.eu/MassBank-api'
ROOT = Path(__file__).resolve().parent
UPSTREAM = threading.BoundedSemaphore(4)
SEARCH_LOCK = threading.Lock()
SEARCH_TIMES = deque()
STRUCTURE = threading.BoundedSemaphore(1)
class Handler(BaseHTTPRequestHandler):
    def respond(self, status, data, kind='application/json'):
        self.send_response(status); self.send_header('Content-Type',kind); self.send_header('Content-Length',str(len(data))); self.send_header('Cache-Control','no-store'); self.send_header('X-Content-Type-Options','nosniff'); self.send_header('Referrer-Policy','no-referrer'); self.end_headers(); self.wfile.write(data)
    def setup(self):
        super().setup()
        self.connection.settimeout(15)
    def do_GET(self):
        u=urlsplit(self.path)
        if u.path in ('/','/index.html'):
            return self.respond(200,(ROOT/'index.html').read_bytes(),'text/html; charset=utf-8')
        if u.path == '/health':
            return self.respond(200,b'{"status":"ok","note":"Server only; does not check MassBank"}')
        if u.query or not re.fullmatch(r'/api/records/[A-Za-z0-9_-]{1,128}',u.path) or u.path.endswith('/search'):
            return self.respond(404,b'{"error":"Not found"}')
        return self.proxy(u.path[4:])
    def proxy(self,path):
        if not UPSTREAM.acquire(timeout=3):
            return self.respond(503,b'{"error":"Server busy. Retry shortly."}')
        try:
            with urlopen(Request(BASE+path,headers={'Accept':'application/json','User-Agent':'SpectraLab-hosted-prototype/1.0'}),timeout=65) as r:
                data=r.read(20_000_001)
                if len(data)>20_000_000: raise ValueError('Response too large')
                json.loads(data)
                return self.respond(200,data)
        except HTTPError as e:
            return self.respond(e.code,json.dumps({'error':f'MassBank HTTP {e.code}'}).encode())
        except Exception:
            return self.respond(502,b'{"error":"MassBank unavailable or returned an invalid response. Try the official site."}')
        finally:
            UPSTREAM.release()
    def do_POST(self):
        if self.path == '/api/search':
            try:
                n=int(self.headers.get('Content-Length','0'))
                if not 0<n<=10000: raise ValueError('Invalid request size')
                raw=json.loads(self.rfile.read(n))['query']
                q=parse_qs(raw,strict_parsing=True)
                if set(q)-{'peak_list','peak_list_threshold','ms_type','ion_mode'} or any(len(v)!=1 for v in q.values()): raise ValueError('Unsupported search parameters')
                peaks=q['peak_list'][0].split(','); threshold=float(q['peak_list_threshold'][0])
                if not 3<=len(peaks)<=350 or not 0<=threshold<=1: raise ValueError('Invalid peaks or threshold')
                for peak in peaks:
                    mz,intensity=map(float,peak.split(';'))
                    if not math.isfinite(mz) or not math.isfinite(intensity) or not 0<mz<=1e6 or not 0<=intensity<=999.001: raise ValueError('Invalid peak value')
                if 'ms_type' in q and q['ms_type'][0] not in ('MS','MS2','MS3','MS4'): raise ValueError('Invalid MS level')
                if 'ion_mode' in q and q['ion_mode'][0] not in ('POSITIVE','NEGATIVE'): raise ValueError('Invalid ion mode')
                query=urlencode(q,doseq=True)
                if len(query)>7500: raise ValueError('Query too long')
            except Exception:
                return self.respond(400,b'{"error":"Invalid spectral search request"}')
            with SEARCH_LOCK:
                now=time.monotonic()
                while SEARCH_TIMES and now-SEARCH_TIMES[0]>60: SEARCH_TIMES.popleft()
                allowed=len(SEARCH_TIMES)<12
                if allowed: SEARCH_TIMES.append(now)
            if not allowed: return self.respond(429,b'{"error":"Shared demo search limit reached. Retry in a minute."}')
            return self.proxy('/records/search?'+query)
        if self.path == '/structure':
            if not STRUCTURE.acquire(blocking=False): return self.respond(503,b'{"error":"Structure service busy"}')
            try: return self.structure()
            finally: STRUCTURE.release()
        return self.respond(404,b'{"error":"Not found"}')
    def structure(self):
        if self.path != '/structure':
            return self.respond(404,b'{"error":"Not found"}')
        try:
            n=int(self.headers.get('Content-Length','0'))
            if not 0<n<=12000: raise ValueError('Invalid payload size')
            d=json.loads(self.rfile.read(n)); smiles=d['smiles']; loss=float(d['loss']); tol=float(d['tolerance'])
            if not isinstance(smiles,str) or not 0<len(smiles)<=2000 or not math.isfinite(loss) or loss<=0 or not 0<tol<=5: raise ValueError('Invalid structure inputs')
            try:
                from rdkit import Chem
                from rdkit.Chem import rdMolDescriptors, Draw, rdDepictor
            except ImportError:
                return self.respond(503,b'{"error":"Optional RDKit missing. Install with python3 -m pip install rdkit, then restart the local server."}')
            mol=Chem.MolFromSmiles(smiles)
            if mol is None or mol.GetNumAtoms()>150 or len(Chem.GetMolFrags(mol))!=1 or any(a.GetFormalCharge()!=0 for a in mol.GetAtoms()): raise ValueError('Provide one neutral, valid molecule of at most 150 atoms')
            candidates=[]; highlights=set()
            for bond in mol.GetBonds():
                if bond.IsInRing() or bond.GetBondType()!=Chem.BondType.SINGLE: continue
                idx=bond.GetIdx(); cut=Chem.RWMol(mol); cut.RemoveBond(bond.GetBeginAtomIdx(),bond.GetEndAtomIdx())
                try:
                    # RDKit adds implicit H where applicable. No mechanistic ion prediction.
                    fragments=Chem.GetMolFrags(cut.GetMol(),asMols=True,sanitizeFrags=True)
                    if len(fragments)!=2: continue
                    for frag in fragments:
                        mass=rdMolDescriptors.CalcExactMolWt(frag)
                        if abs(loss-mass)<=tol:
                            highlights.add(idx); candidates.append(dict(bond=idx+1,formula=rdMolDescriptors.CalcMolFormula(frag),mass=mass,error=loss-mass))
                except Exception: continue
            rdDepictor.Compute2DCoords(mol)
            drawer=Draw.rdMolDraw2D.MolDraw2DSVG(640,330)
            drawer.drawOptions().clearBackground=True
            drawer.DrawMolecule(mol,highlightAtoms=[],highlightBonds=sorted(highlights),highlightBondColors={i:(0.75,0.39,0.23) for i in highlights});drawer.FinishDrawing()
            svg=drawer.GetDrawingText().encode('utf-8')
            return self.respond(200,json.dumps({'svgBase64':base64.b64encode(svg).decode('ascii'),'candidates':candidates}).encode())
        except Exception as e:
            return self.respond(400,json.dumps({'error':str(e)[:500]}).encode())
    def log_message(self, fmt, *args):
        pass
class BoundedServer(ThreadingHTTPServer):
    daemon_threads=True
    def __init__(self,*args):
        self.slots=threading.BoundedSemaphore(16)
        super().__init__(*args)
    def process_request(self,request,address):
        if not self.slots.acquire(blocking=False):
            try: request.sendall(b'HTTP/1.0 503 Service Unavailable\r\nContent-Length: 0\r\n\r\n')
            except OSError: pass
            self.shutdown_request(request)
            return
        try: super().process_request(request,address)
        except BaseException:
            self.slots.release()
            raise
    def process_request_thread(self,*args):
        try: super().process_request_thread(*args)
        finally: self.slots.release()
if __name__=='__main__':
    port=int(os.environ.get('PORT','8765'))
    host='0.0.0.0' if 'PORT' in os.environ else '127.0.0.1'
    server=BoundedServer((host,port),Handler)
    print(f'SpectraLab listening on {host}:{port}',flush=True)
    try: server.serve_forever()
    except KeyboardInterrupt: pass
    finally: server.server_close()
