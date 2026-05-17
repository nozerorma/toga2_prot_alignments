#!/usr/bin/env python3
"""
Aggregate HyPhy positive selection results (FUBAR + FEL + MEME) across genes.

Reads PSEL/<gene>/<gene>.{FUBAR,FEL,MEME,SLAC}.json files, extracts key
statistics, and optionally joins with gene_variability.tsv.

Outputs (written to --out_dir):
  fubar_results.tsv   One row per gene: n_pos_sites, max_posterior, mean_posterior
  fubar_sites.tsv     One row per gene×site with posteriors (all sites)
  fel_results.tsv     One row per gene×site with dN/dS and p-values
  meme_results.tsv    One row per gene×site with p-value and beta+
  sel_variability.tsv Join of fubar_results × gene_variability (if --variability_tsv)

Usage:
  python aggregate_positive_selection.py \
      --psel_dir OUT_DIR/PSEL \
      --analyses FUBAR,FEL \
      --out_dir  OUT_DIR/reports/positive_selection \
      [--fubar_threshold 0.9] \
      [--variability_tsv OUT_DIR/reports/variability/gene_variability.tsv]
"""

import argparse
import json
import os
import sys


# ---------------------------------------------------------------------------
# FUBAR parser
# ---------------------------------------------------------------------------

def _headers(d):
    """Normalise MLE headers: handles both ['name', ...] and [['name', 'desc'], ...]."""
    h = d['MLE']['headers']
    return [x[0] if isinstance(x, list) else x for x in h]


def parse_fubar(json_path, threshold=0.9):
    """
    Extract per-site posteriors from a FUBAR JSON.
    Returns (gene_summary_dict, list_of_site_dicts).
    gene_summary_dict keys: n_pos_sites, max_posterior, mean_posterior
    """
    try:
        with open(json_path) as fh:
            d = json.load(fh)
    except Exception as e:
        print(f'WARN {json_path}: {e}', file=sys.stderr)
        return None, []

    try:
        headers = _headers(d)
        content = d['MLE']['content']['0']

        # Locate columns (names vary slightly across HyPhy versions)
        def _idx(candidates):
            for c in candidates:
                if c in headers:
                    return headers.index(c)
            raise ValueError(f'None of {candidates} found in {headers}')

        idx_alpha   = _idx(['alpha'])
        idx_beta    = _idx(['beta'])
        idx_pos     = _idx(['Prob[alpha<beta]', 'P[alpha<beta]'])

        site_rows = []
        posteriors = []
        for i, row in enumerate(content, 1):
            alpha = float(row[idx_alpha])
            beta  = float(row[idx_beta])
            prob_pos = float(row[idx_pos])
            posteriors.append(prob_pos)
            site_rows.append({
                'site':       i,
                'dS':         round(alpha, 4),
                'dN':         round(beta,  4),
                'prob_pos':   round(prob_pos, 6),
                'is_pos_hit': prob_pos >= threshold,
            })

        n_pos = sum(1 for p in posteriors if p >= threshold)
        summary = {
            'n_pos_sites':    n_pos,
            'max_posterior':  round(max(posteriors), 6) if posteriors else 0.0,
            'mean_posterior': round(sum(posteriors) / len(posteriors), 6) if posteriors else 0.0,
        }
        return summary, site_rows

    except (KeyError, ValueError, TypeError, IndexError) as e:
        print(f'WARN {json_path}: FUBAR parse error — {e}', file=sys.stderr)
        return None, []


# ---------------------------------------------------------------------------
# FEL parser
# ---------------------------------------------------------------------------

def parse_fel(json_path):
    """Extract per-site dS, dN, p-value from a FEL JSON."""
    try:
        with open(json_path) as fh:
            d = json.load(fh)
    except Exception as e:
        print(f'WARN {json_path}: {e}', file=sys.stderr)
        return []

    rows = []
    try:
        headers = _headers(d)
        content = d['MLE']['content']['0']

        try:
            idx_alpha = headers.index('alpha')
            idx_beta  = headers.index('beta')
            idx_pval  = headers.index('p-value')
        except ValueError:
            idx_alpha, idx_beta, idx_pval = 0, 1, 4

        for i, site in enumerate(content, 1):
            rows.append({
                'site':  i,
                'dS':    round(float(site[idx_alpha]), 4),
                'dN':    round(float(site[idx_beta]),  4),
                'p_fel': round(float(site[idx_pval]),  6),
            })
    except (KeyError, TypeError, IndexError) as e:
        print(f'WARN {json_path}: FEL parse error — {e}', file=sys.stderr)

    return rows


# ---------------------------------------------------------------------------
# MEME parser
# ---------------------------------------------------------------------------

def parse_meme(json_path):
    """
    Extract per-site episodic positive selection results from a MEME JSON.
    Key columns: alpha (dS), beta+ (dN on selected branches), p+ (proportion),
    p-value (site-level LRT p-value).
    """
    try:
        with open(json_path) as fh:
            d = json.load(fh)
    except Exception as e:
        print(f'WARN {json_path}: {e}', file=sys.stderr)
        return []

    rows = []
    try:
        headers = _headers(d)
        content = d['MLE']['content']['0']

        def _idx(candidates):
            for c in candidates:
                if c in headers:
                    return headers.index(c)
            raise ValueError(f'None of {candidates} in {headers}')

        idx_alpha = _idx(['alpha'])
        idx_betap = _idx(['beta+', 'beta-'])   # beta+ = dN on positively selected branches
        idx_pp    = _idx(['p+', 'fraction of branches under selection'])
        idx_pval  = _idx(['p-value'])

        for i, site in enumerate(content, 1):
            rows.append({
                'site':   i,
                'dS':     round(float(site[idx_alpha]), 4),
                'beta+':  round(float(site[idx_betap]), 4),
                'p+':     round(float(site[idx_pp]),    4),
                'p_meme': round(float(site[idx_pval]),  6),
            })
    except (KeyError, ValueError, TypeError, IndexError) as e:
        print(f'WARN {json_path}: MEME parse error — {e}', file=sys.stderr)

    return rows


# ---------------------------------------------------------------------------
# SLAC parser
# ---------------------------------------------------------------------------

def parse_slac(json_path):
    """Extract per-site dS, dN, p+ from a SLAC JSON."""
    try:
        with open(json_path) as fh:
            d = json.load(fh)
    except Exception as e:
        print(f'WARN {json_path}: {e}', file=sys.stderr)
        return []

    rows = []
    try:
        by_site = d['MLE']['content']['0']
        for i, site in enumerate(by_site, 1):
            # SLAC columns: ES, EN, S, N, dS, dN, dS-dN, p+, p-
            rows.append({
                'site':    i,
                'dS':      round(float(site[4]), 4),
                'dN':      round(float(site[5]), 4),
                'p_slac+': round(float(site[7]), 6),
            })
    except (KeyError, TypeError, IndexError) as e:
        print(f'WARN {json_path}: SLAC parse error — {e}', file=sys.stderr)

    return rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Aggregate HyPhy positive selection results.')
    parser.add_argument('--psel_dir', required=True,
                        help='Directory containing PSEL/<gene>/ subdirectories')
    parser.add_argument('--analyses', default='FUBAR,FEL',
                        help='Comma-separated analyses to aggregate (default: FUBAR,FEL)')
    parser.add_argument('--out_dir', required=True, help='Output directory for TSVs')
    parser.add_argument('--fubar_threshold', type=float, default=0.9,
                        help='Posterior probability threshold for FUBAR positive site (default: 0.9)')
    parser.add_argument('--variability_tsv', default=None,
                        help='gene_variability.tsv to join with FUBAR gene-level results')
    args = parser.parse_args()

    analyses = [a.strip().upper() for a in args.analyses.split(',')]
    os.makedirs(args.out_dir, exist_ok=True)

    genes = sorted(
        d for d in os.listdir(args.psel_dir)
        if os.path.isdir(os.path.join(args.psel_dir, d))
    )

    # ── FUBAR ─────────────────────────────────────────────────────────────────
    if 'FUBAR' in analyses:
        fubar_rows = []
        fubar_site_path = os.path.join(args.out_dir, 'fubar_sites.tsv')
        n_site_rows = 0

        with open(fubar_site_path, 'w') as sfh:
            sfh.write('gene\tsite\tdS\tdN\tprob_pos\tis_pos_hit\n')
            for gene in genes:
                jp = os.path.join(args.psel_dir, gene, f'{gene}.FUBAR.json')
                if not os.path.isfile(jp):
                    continue
                summary, sites = parse_fubar(jp, threshold=args.fubar_threshold)
                if summary is not None:
                    fubar_rows.append({'gene': gene, **summary})
                for s in sites:
                    sfh.write(f"{gene}\t{s['site']}\t{s['dS']}\t{s['dN']}\t"
                              f"{s['prob_pos']}\t{int(s['is_pos_hit'])}\n")
                    n_site_rows += 1

        fubar_path = os.path.join(args.out_dir, 'fubar_results.tsv')
        with open(fubar_path, 'w') as fh:
            fh.write('gene\tn_pos_sites\tmax_posterior\tmean_posterior\n')
            for r in sorted(fubar_rows, key=lambda x: -x['n_pos_sites']):
                fh.write(f"{r['gene']}\t{r['n_pos_sites']}\t"
                         f"{r['max_posterior']}\t{r['mean_posterior']}\n")
        print(f'Written: {fubar_path} ({len(fubar_rows)} genes)', flush=True)
        print(f'Written: {fubar_site_path} ({n_site_rows} gene×site rows)', flush=True)

        # ── Join with variability ────────────────────────────────────────────
        if args.variability_tsv and os.path.isfile(args.variability_tsv):
            var_data = {}
            with open(args.variability_tsv) as fh:
                header = fh.readline().rstrip().split('\t')
                for line in fh:
                    parts = line.rstrip().split('\t')
                    if parts:
                        var_data[parts[0]] = dict(zip(header[1:], parts[1:]))

            sv_path = os.path.join(args.out_dir, 'sel_variability.tsv')
            var_cols = ['n_seqs', 'n_positions', 'mean_variability',
                        'mean_gap_fraction', 'pct_high_gap']
            with open(sv_path, 'w') as fh:
                fh.write('gene\tn_pos_sites\tmax_posterior\tmean_posterior\t' +
                         '\t'.join(var_cols) + '\n')
                for r in sorted(fubar_rows, key=lambda x: -x['n_pos_sites']):
                    vr = var_data.get(r['gene'], {})
                    vcols = '\t'.join(vr.get(c, 'NA') for c in var_cols)
                    fh.write(f"{r['gene']}\t{r['n_pos_sites']}\t"
                             f"{r['max_posterior']}\t{r['mean_posterior']}\t{vcols}\n")
            print(f'Written: {sv_path}', flush=True)

    # ── FEL ───────────────────────────────────────────────────────────────────
    if 'FEL' in analyses:
        fel_path = os.path.join(args.out_dir, 'fel_results.tsv')
        n_rows = 0
        with open(fel_path, 'w') as fh:
            fh.write('gene\tsite\tdS\tdN\tp_fel\n')
            for gene in genes:
                jp = os.path.join(args.psel_dir, gene, f'{gene}.FEL.json')
                if not os.path.isfile(jp):
                    continue
                for row in parse_fel(jp):
                    fh.write(f"{gene}\t{row['site']}\t{row['dS']}\t{row['dN']}\t{row['p_fel']}\n")
                    n_rows += 1
        print(f'Written: {fel_path} ({n_rows} gene×site rows)', flush=True)

    # ── MEME ──────────────────────────────────────────────────────────────────
    if 'MEME' in analyses:
        meme_path = os.path.join(args.out_dir, 'meme_results.tsv')
        n_rows = 0
        with open(meme_path, 'w') as fh:
            fh.write('gene\tsite\tdS\tbeta+\tp+\tp_meme\n')
            for gene in genes:
                jp = os.path.join(args.psel_dir, gene, f'{gene}.MEME.json')
                if not os.path.isfile(jp):
                    continue
                for row in parse_meme(jp):
                    fh.write(f"{gene}\t{row['site']}\t{row['dS']}\t{row['beta+']}\t"
                             f"{row['p+']}\t{row['p_meme']}\n")
                    n_rows += 1
        print(f'Written: {meme_path} ({n_rows} gene×site rows)', flush=True)

    # ── SLAC ──────────────────────────────────────────────────────────────────
    if 'SLAC' in analyses:
        slac_path = os.path.join(args.out_dir, 'slac_results.tsv')
        n_rows = 0
        with open(slac_path, 'w') as fh:
            fh.write('gene\tsite\tdS\tdN\tp_slac+\n')
            for gene in genes:
                jp = os.path.join(args.psel_dir, gene, f'{gene}.SLAC.json')
                if not os.path.isfile(jp):
                    continue
                for row in parse_slac(jp):
                    fh.write(f"{gene}\t{row['site']}\t{row['dS']}\t{row['dN']}\t{row['p_slac+']}\n")
                    n_rows += 1
        print(f'Written: {slac_path} ({n_rows} gene×site rows)', flush=True)


if __name__ == '__main__':
    main()
