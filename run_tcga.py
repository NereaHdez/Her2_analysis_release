"""
run_tcga.py - Orquestador del pipeline TCGA
============================================
Lanza los pasos del analisis (tcga_pipeline/stepNN_*.py) de forma selectiva,
cargando los datos UNA sola vez (common.load_data) y pasandolos a cada paso.

Uso:
  python run_tcga.py --all                 # todos los pasos en orden
  python run_tcga.py --steps 1,4,6         # solo pasos 1, 4 y 6
  python run_tcga.py --steps 7-11          # rango de pasos 7 a 11
  python run_tcga.py --list                # lista los pasos disponibles
  python run_tcga.py --all --force         # reconstruye la cache de datos primero

Pasos disponibles:
  01 distribution   06 rppa          11 cptac
  02 table1         07 ish           12 gse199633
  03 molecular_fig  08 cna           13 sensitivity
  04 logistic       09 mechanism     14 g3
  05 cdh1           10 metabric      15 summary
"""
import os, sys, argparse, importlib, glob, traceback, time

PIPE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tcga_pipeline')
sys.path.insert(0, PIPE)

try:
    sys.stdout.reconfigure(encoding='utf-8')
except Exception:
    pass


def discover():
    """Devuelve dict num(str2) -> (modulo, nombre_fichero)."""
    steps = {}
    for path in sorted(glob.glob(os.path.join(PIPE, 'step*.py'))):
        name = os.path.splitext(os.path.basename(path))[0]   # step04_logistic
        num = name[4:6]
        steps[num] = name
    return steps


def parse_selection(sel, available):
    """'1,4,6' o '7-11' -> lista ordenada de num str ('01','04',...)."""
    chosen = []
    for tok in sel.split(','):
        tok = tok.strip()
        if '-' in tok:
            a, b = tok.split('-')
            for n in range(int(a), int(b) + 1):
                chosen.append(f'{n:02d}')
        elif tok:
            chosen.append(f'{int(tok):02d}')
    return [c for c in chosen if c in available]


def main():
    ap = argparse.ArgumentParser(description='Orquestador pipeline TCGA',
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__)
    ap.add_argument('--all', action='store_true', help='ejecutar todos los pasos')
    ap.add_argument('--steps', type=str, help='seleccion: "1,4,6" o "7-11"')
    ap.add_argument('--list', action='store_true', help='listar pasos')
    ap.add_argument('--force', action='store_true', help='reconstruir cache de datos')
    args = ap.parse_args()

    available = discover()

    if args.list or (not args.all and not args.steps):
        print('Pasos disponibles:')
        for num, name in available.items():
            print(f'  {num}  {name[7:]}')
        if not args.list:
            print('\nUsa --all o --steps. Ej: python run_tcga.py --steps 1,4,6')
        return

    if args.all:
        selected = list(available.keys())
    else:
        selected = parse_selection(args.steps, available)

    if not selected:
        print('Ningun paso valido seleccionado.'); return

    # Cargar datos UNA vez
    import common
    ctx = common.load_data(force=args.force)

    print(f'\nEjecutando {len(selected)} paso(s): {", ".join(selected)}')
    ok, fail = [], []
    for num in selected:
        name = available[num]
        t0 = time.time()
        try:
            mod = importlib.import_module(name)
            importlib.reload(mod)
            mod.run(ctx)
            ok.append(num)
            print(f'  [OK] {name} ({time.time()-t0:.1f}s)')
        except Exception:
            fail.append(num)
            print(f'  [FALLO] {name}:')
            traceback.print_exc()

    print(f'\n=== Resumen: {len(ok)} OK, {len(fail)} fallos ===')
    if fail:
        print('Fallaron:', ', '.join(available[n] for n in fail))


if __name__ == '__main__':
    main()
