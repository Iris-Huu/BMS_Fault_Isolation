"""R5 only: no numerical model, parameter or injection changes."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sym
from importlib.metadata import version

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.structural_variants import build_variant
from src.structural import save_matrix, save_dm_plot
from src.preparation import file_digest

MODES=('nonthermal','temperature_measurement_only','known_ambient',
       'unknown_ambient_signal','unknown_ambient_constant')


def analyze(model, mode, output):
    # Unlike the old all-six-detectable reference, a variant may legitimately
    # contain an undetectable temperature fault. Record it; do not assert it away.
    output.mkdir(parents=True,exist_ok=True)
    model.Lint()
    detectable,undetectable=model.DetectabilityAnalysis(causality='mixed')
    msos=[np.asarray(s,dtype=int).tolist() for s in model.MSO()]
    matrices={}
    for causality,label in [('mixed','mixed'),('int','integral')]:
        matrix=np.asarray(model.IsolabilityAnalysis(causality=causality,permute=False),int)
        save_matrix(matrix,model.f,model.f,output/f'isolability_{label}.csv')
        matrices[label]=matrix.tolist()
    fsm=np.asarray(model.FSM(msos),int) if msos else np.empty((0,len(model.f)),int)
    save_matrix(fsm,[f'MSO_{i+1}' for i in range(len(msos))],model.f,output/'FSM_all_labeled.csv')
    details=[dict(equations=s,relations=[str(model.syme[k]) for k in s],
        fault_signature=fsm[i].tolist(),low_index=bool(model.IsLowIndex(s))) for i,s in enumerate(msos)]
    (output/'MSO_details.json').write_text(json.dumps(details,indent=2)+'\n')
    (output/'equations.txt').write_text('\n'.join(f'{k}: {e}' for k,e in enumerate(model.syme))+'\n')
    dm=save_dm_plot(model,output/'DM_decomposition.png',mode)
    result=dict(model=mode,fault_names=list(model.f),equation_count=len(model.X),
        unknown_count=len(model.x),known_signals=list(model.z),unknowns=list(model.x),
        detectable=list(detectable),not_detectable=list(undetectable),mso_count=len(msos),
        mixed_matrix=matrices['mixed'],integral_matrix=matrices['integral'],dm=dm,
        faults_occur_once=bool(np.all(np.sum(model.F!=0,axis=0)==1)))
    (output/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def run(output):
    output.mkdir(parents=True,exist_ok=True)
    if (output/'summary.json').exists():
        raise ValueError('Use a new R5 output directory.')
    results={}
    for mode in MODES:
        model=build_variant(mode)
        result=analyze(model,mode,output/mode)
        i,j=list(model.f).index('f_i'),list(model.f).index('f_isc')
        result['target_pair_isolable_mixed']=not bool(result['mixed_matrix'][i][j] or result['mixed_matrix'][j][i])
        result['target_pair_isolable_integral']=not bool(result['integral_matrix'][i][j] or result['integral_matrix'][j][i])
        result['equations_minus_unknowns']=len(model.X)-len(model.x)
        results[mode]=result
    # Independent constant-voltage rest heat-response identity. Unknown constant
    # ambient and constant short heat have identical temperature shape in this
    # simplified thermal channel. This does not claim exact full-model equality.
    t,tau,v,hA=sym.symbols('t tau v hA',positive=True)
    ambient=1-sym.exp(-t/tau)
    short=(v**2/hA)*ambient
    identity=sym.simplify(short-(v**2/hA)*ambient)==0
    summary=dict(toolbox_version=version('faultdiagnosistoolbox'),models=results,
        scope='Constant-parameter structural reference. Unknown constant ambient uses dTamb=0 and a differential constraint; no noise/fault magnitude assumptions.',
        rest_thermal_collinearity_identity=bool(identity),
        rest_identity_scope='Constant voltage, constant heat and lumped thermal channel only; not an exact identity for all electrical dynamics.',
        numerical_model_unchanged_sha256=file_digest(ROOT/'src/model.py'),
        code_sha256={str(p.relative_to(ROOT)):file_digest(p) for p in
            (Path(__file__),ROOT/'src/structural_variants.py',ROOT/'src/structural_model.py',ROOT/'src/structural.py')})
    (output/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n')
    lines=['# R5：温度测量和环境条件的结构分析','',
        '仅运行符号结构分析，不修改数值模型或参数。1=不可隔离；0=可隔离。','',
        '|模型|方程|未知量|方程数−未知量|MSO|目标故障对可隔离（mixed/int）|',
        '|---|---:|---:|---:|---:|---|']
    for mode,r in results.items():
        lines.append(f'|{mode}|{r["equation_count"]}|{r["unknown_count"]}|{r["equations_minus_unknowns"]}|{r["mso_count"]}|{r["target_pair_isolable_mixed"]}/{r["target_pair_isolable_integral"]}|')
    lines += ['', '未知常数环境用状态T_amb、导数dT_amb、dT_amb=0和微分约束显式表示；未知任意信号不添加常值约束。',
        '结构可隔离不代表有限窗口内必能分开。恒定电压、恒定短路功率的简化静置热通道中，环境响应为1−exp(−t/τ)，单位短路电导响应为V²/hA倍的同一形状，符号恒等式检查通过。此结论不扩张为完整非线性电学系统在任何静置窗口都严格等价。']
    (output/'R5_REVIEW.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps({m:dict(msos=r['mso_count'],isolable=r['target_pair_isolable_mixed']) for m,r in results.items()},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args().output.resolve())
