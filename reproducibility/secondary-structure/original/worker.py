"""Single-protein, no-label worker. No imports/builtins beyond the positive list are exposed."""
import ast,builtins,json,math,resource,sys
FUNCS='abs all any bool chr dict enumerate filter float int len list map max min ord pow range reversed round set sorted str sum tuple zip'.split()
FUNCS=[k for k in FUNCS if k not in ('chr','ord','pow')]
MATH='ceil cos exp fabs floor log log1p pi sin sqrt tanh'.split()
METHODS='append copy count endswith extend find get index items join keys lower pop reverse sort split startswith strip upper values'.split()
NODES=set(('Module FunctionDef arguments arg Return Assign AugAssign For While If Expr Pass Break Continue BoolOp BinOp UnaryOp '
           'IfExp Dict Set ListComp SetComp DictComp GeneratorExp comprehension Compare Call Constant Attribute Subscript Name '
           'List Tuple Slice Load Store And Or Add Sub Mult Div FloorDiv Mod Pow UAdd USub Not Eq NotEq Lt LtE Gt GtE Is IsNot In NotIn keyword').split())
class Invalid(Exception):pass
def allow(cond):
    if not cond:raise Invalid()
def check(src):
    allow(type(src) is str and len(src.encode())<=8192 and len(src.splitlines())<=170)
    t=ast.parse(src);allnodes=list(ast.walk(t))
    allow(len(allnodes)<=2400)
    for node in t.body:
        allow(isinstance(node,ast.FunctionDef))
    names=[n.name for n in t.body]
    allow(len(set(names))==len(names) and 'predict' in names)
    predict=t.body[names.index('predict')]
    allow(len(predict.args.args)==1 and predict.args.args[0].arg=='seq')
    for n in allnodes:
        allow(type(n).__name__ in NODES)
        if isinstance(n,ast.FunctionDef):
            allow(n in t.body and not n.decorator_list and n.returns is None and not n.name.startswith('_') and n.name not in FUNCS+['math'])
        if isinstance(n,ast.arguments):
            allow(not (n.defaults or n.kw_defaults or n.kwonlyargs or n.posonlyargs or n.vararg or n.kwarg))
        if isinstance(n,ast.arg):allow(not n.arg.startswith('_') and not n.annotation)
        if isinstance(n,ast.Name):allow(not n.id.startswith('_') and (not isinstance(n.ctx,ast.Store) or n.id not in FUNCS+names+['math']))
        if isinstance(n,ast.Attribute):
            allow(isinstance(n.ctx,ast.Load) and (n.attr in METHODS or (n.attr in MATH and isinstance(n.value,ast.Name) and n.value.id=='math')))
        if isinstance(n,ast.Call):
            allow((isinstance(n.func,ast.Name) and n.func.id in names+FUNCS) or isinstance(n.func,ast.Attribute))
            allow(all(k.arg in ('key','reverse') for k in n.keywords))
        if isinstance(n,ast.Constant):
            v=n.value
            allow(v is None or type(v) in (bool,float,int,str))
            if type(v) is str:allow(len(v)<=100 and '__' not in v)
            if type(v) in (int,float):allow(abs(v)<=1e6)
    return t
def run(src,seq):
    t=check(src)
    env={'__builtins__':{k:getattr(builtins,k) for k in FUNCS},'math':math}
    exec(compile(t,'candidate','exec',dont_inherit=True),env,env)
    out=env['predict'](seq)
    allow(type(out) is str and len(out)==len(seq) and set(out)<=set('HEC'))
    return out
def main():
    resource.setrlimit(resource.RLIMIT_CPU,(3,3))
    resource.setrlimit(resource.RLIMIT_AS,(192*1024**2,192*1024**2))
    resource.setrlimit(resource.RLIMIT_FSIZE,(0,0))
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    resource.setrlimit(resource.RLIMIT_NOFILE,(3,3))
    try:
        src,s=json.loads(sys.stdin.buffer.read(20000))
        out=run(src,s)
    except BaseException:
        sys.exit(2)
    sys.stdout.write(out)
if __name__=='__main__':main()
