import argparse, math

parser = argparse.ArgumentParser()
parser.add_argument('--clients', help='filepath of weighted clients csv', type=str)
parser.add_argument('--ds', help='filepath of *.ds', type=str)
parser.add_argument('--k', help='number of facilities to open', type=int, default=10)
parser.add_argument('--p', help='lp norm of objective', type=int, default=2)
parser.add_argument('--tau', help='used in discretizing distance function in algorithm', type=float, default=2)
parser.add_argument('--z', help='proportion of each color to be outliers', type=float, default=0.01)
parser.add_argument('--path', help='saving path', type=str, default='input.in')
parser.add_argument('--color-idx', help='index of color to cluster in .ds file (0-indexed)', type=int, default=0)
args = parser.parse_args()

num_color = 0
color_to_cnt = dict()
original_clients = []
clients = []
dim = 0
facilities = set()

with open(args.clients, 'r') as f:
    inp = f.readline()
    dim = len(inp.split(',')) - 3

    for line in f:
        line = line.split(',')
        weight = int(line[-1])
        coords = tuple(line[1:1+dim])
        color = int(line[-2])

        if len(coords) != dim:
            print('WARNING: client have different length coordinates')

        num_color = max(num_color, color+1)
        if weight == 0:
            continue

        color_to_cnt[color] = color_to_cnt.get(color, 0) + weight
        facilities.add(coords)

        coords = coords + (str(color), str(weight))
        clients.append(coords)

ori_cli_color_to_idx = {}
ori_cli_color_cnt = []
with open(args.ds, 'r') as f:
    inp = f.readline()
    while inp.startswith('#'):
        inp = f.readline()
    n = int(inp.split()[1])
    inp = f.readline().split()
    print(f'clustering by {inp[args.color_idx + 1]}')
    
    for _ in range(n):
        inp = f.readline().split()
        coords = tuple(inp[1:1+dim])
        color = inp[dim+1+args.color_idx]

        if color not in ori_cli_color_to_idx:
            ori_cli_color_to_idx[color] = len(ori_cli_color_to_idx)
            ori_cli_color_cnt.append(0)
        color = ori_cli_color_to_idx[color]
        ori_cli_color_cnt[color] += 1

        original_clients.append(coords + (str(color),))

with open(args.path, 'w') as f:
    f.write(f'{len(clients)} {len(facilities)} {num_color} {args.k} {dim} {args.p} {args.tau}\n\n')
    m = list(map(lambda a: math.ceil((1 - args.z) * color_to_cnt.get(a, 0)), range(num_color)))
    f.write(f'{' '.join(map(str, m))}\n\n')

    for client in clients:
        f.write(f'{' '.join(client)}\n')

    f.write('\n')

    for facility in facilities:
        f.write(f'{' '.join(facility)}\n')
    f.write('\n')

    f.write(f'{len(original_clients)} {len(ori_cli_color_cnt)}\n')
    m = list(map(lambda a: math.ceil((1 - args.z) * a), ori_cli_color_cnt))
    f.write(f'{' '.join(map(str, m))}\n')
    for client in original_clients:
        f.write(f'{' '.join(client)}\n')

