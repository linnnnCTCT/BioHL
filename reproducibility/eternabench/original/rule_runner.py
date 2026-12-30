"""Trusted one-way child. Stdin contains code and unlabelled, previously recorded sequences only.
This is validation and resource limiting, not an operating-system security boundary.
"""
import ast,sys,math,builtins,json,re,resource
BUILTINS='abs all any bool dict enumerate float int len list max min pow range reversed round set sorted str sum tuple zip'.split()
METHODS='append extend pop add discard get items keys values count index find rfind startswith endswith join copy sort reverse clear update setdefault remove union intersection'.split()
MATH='sqrt exp log log1p log2 log10 expm1 tanh sinh cosh sin cos pi e floor ceil fabs fsum isfinite inf copysign erf pow'.split()
BLOCKED=(ast.With,ast.AsyncWith,ast.Try,ast.TryStar,ast.Raise,ast.Assert,ast.Delete,ast.ClassDef,ast.AsyncFunctionDef,ast.Yield,ast.YieldFrom,ast.Await,ast.AsyncFor,ast.Global,ast.Nonlocal,ast.ImportFrom,ast.Match,ast.NamedExpr,ast.JoinedStr)
class Reject(Exception):pass
def valid(source):
    if len(source.encode())>12288 or len(source.splitlines())>240:raise Reject('size')
    top=ast.parse(source)
    if not any(isinstance(n,ast.FunctionDef) and n.name=='predict' for n in top.body):raise Reject('no predict')
    for n in top.body:
        if isinstance(n,ast.FunctionDef):
            if n.decorator_list or n.returns or n.args.defaults or n.args.kw_defaults or n.args.vararg or n.args.kwarg:raise Reject('function form')
        elif isinstance(n,ast.Import):
            if len(n.names)!=1 or n.names[0].name!='math' or n.names[0].asname:raise Reject('only import math')
        elif isinstance(n,ast.Assign):
            if len(n.targets)!=1 or not isinstance(n.targets[0],ast.Name) or type(ast.literal_eval(n.value)) not in (int,float,str):raise Reject('module constants')
        elif not (isinstance(n,ast.Expr) and isinstance(n.value,ast.Constant) and isinstance(n.value.value,str)):raise Reject('top level')
    for n in ast.walk(top):
        if isinstance(n,BLOCKED):raise Reject('forbidden statement')
        if isinstance(n,ast.FunctionDef) and (n.decorator_list or n.returns):raise Reject('decorator or annotation')
        if isinstance(n,ast.arg) and (n.annotation or n.arg.startswith('_')):raise Reject('argument')
        if isinstance(n,ast.Name) and (n.id.startswith('__') or n.id in ('eval','exec','open','globals','locals','exit','dir','compile','input','print','vars','getattr','setattr','delattr','type','breakpoint','help','memoryview','bytes','bytearray','object','super','format','id','hash')):raise Reject('forbidden identifier')
        if isinstance(n,ast.Attribute):
            ok=isinstance(n.value,ast.Name) and n.value.id=='math' and n.attr in MATH
            if not isinstance(n.ctx,ast.Load) or not (ok or n.attr in METHODS):raise Reject('attribute')
        if isinstance(n,ast.Constant):
            v=n.value
            if isinstance(v,str) and (len(v)>160 or '__' in v or re.search(r'[ACGU]{9}',v,re.I)):raise Reject('long literal')
            if isinstance(v,(bytes,complex)) or (isinstance(v,(float,int)) and (not math.isfinite(v) or abs(v)>1e10)):raise Reject('literal')
        if isinstance(n,(ast.List,ast.Tuple,ast.Set)) and len(n.elts)>32: raise Reject('table')
        if isinstance(n,ast.Dict) and len(n.keys)>32:raise Reject('table')
    top.body=[n for n in top.body if not isinstance(n,ast.Import)]
    return compile(top,'<frozen-rule>','exec')
def respond():
    request=json.load(sys.stdin)
    code=valid(request['source'])
    response=[]
    for s in request['items']:
        if not re.fullmatch('[ACGU]{70,110}',s):raise Reject('input provenance')
        env={'__builtins__':{k:getattr(builtins,k) for k in BUILTINS},'math':math}
        exec(code,env)
        y=env['predict'](s)
        if type(y) not in (list,tuple) or len(y)!=len(s):raise Reject('output length')
        if any(type(v) not in (float,int) or not math.isfinite(v) or abs(v)>10 for v in y):raise Reject('prediction format')
        response.append(list(y))
    return response
if __name__=='__main__':
    resource.setrlimit(resource.RLIMIT_AS,(536870912,536870912))
    resource.setrlimit(resource.RLIMIT_CPU,(300,301))
    resource.setrlimit(resource.RLIMIT_FSIZE,(0,0))
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    try: print(json.dumps({'ok':respond()},allow_nan=False,separators=(',',':')))
    except Reject as e: print(json.dumps({'error':str(e)[:40]}))
    except BaseException as e: print(json.dumps({'error':type(e).__name__[:40]}))
