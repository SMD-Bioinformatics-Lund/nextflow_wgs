#!/usr/bin/env python3
import argparse
import base64
import csv
import html
import os
from datetime import date

def encode_image_base64(image_path):
    if not image_path or not os.path.exists(image_path):
        return None
    ext = os.path.splitext(image_path)[1].lower()
    mime = {
        '.svg': 'image/svg+xml',
        '.png': 'image/png',
        '.jpg': 'image/jpeg',
        '.jpeg': 'image/jpeg'
    }.get(ext, 'image/png')
    with open(image_path, 'rb') as f:
        b64 = base64.b64encode(f.read()).decode('ascii')
    return f"data:{mime};base64,{b64}"

def parse_metrics(csv_path):
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"Hittar inte rapportfilen: {csv_path}")

    with open(csv_path, 'r', encoding='utf-8', errors='ignore') as f:
        sample = f.read(2048)
        f.seek(0)
        dialect = csv.Sniffer().sniff(sample, delimiters=',\t')
        reader = csv.DictReader(f, dialect=dialect)
        try:
            row = next(reader)
        except StopIteration:
            raise ValueError("Filen saknar datarader.")

    return {
        'variants': int(row['variants_matched']),
        'score': float(row['prs_sum']),
        'sd': float(row['gp_accuracy_sd']),
        'ci_low': float(row['gp_accuracy_ci_low']),
        'ci_high': float(row['gp_accuracy_ci_high']),
        'z_norm2': float(row['z_norm2']),
        'assigned_pop': row['assigned_pop'],
        'top_3': row['top_3_ancestries'],
        'pct_1khp': float(row['pct_1khp']),
        'ci_low_1khp': float(row['rank_ci_low_1khp']),
        'ci_high_1khp': float(row['rank_ci_high_1khp']),
        'pct_local': row.get('pct_local', 'NA'),
        'ci_low_local': row.get('rank_ci_low_local', 'NA'),
        'ci_high_local': row.get('rank_ci_high_local', 'NA'),
        'local_n': int(row.get('local_ref_n', 0))
    }

def classify_risk(pct_val):
    if pct_val in ('NA', None, ''):
        return "Ej beräknad", "neutral", ""
    val = float(pct_val)
    if val >= 80.0:
        return "Hög Genetisk Risk", "high", "&ge; 80:e percentilen"
    elif val <= 20.0:
        return "Låg Genetisk Risk", "low", "&le; 20:e percentilen"
    return "Intermediär Genetisk Risk", "mid", "21:a–79:e percentilen"

def generate_html(csv_path, sample_id, pgs_id, output_html, image_path=None):
    m = parse_metrics(csv_path)
    today = date.today().isoformat()
    logo_uri = encode_image_base64(image_path)
    logo_html = f'<img src="{logo_uri}" alt="Logotyp" class="logo">' if logo_uri else ""

    has_local = m['pct_local'] != 'NA' and m['local_n'] > 0
    primary_pct = m['pct_local'] if has_local else f"{m['pct_1khp']:.2f}"
    primary_source = f"Sydsvensk referenskohort (N = {m['local_n']:,})" if has_local else f"1KHP ({html.escape(m['assigned_pop'])})"
    primary_label, primary_cls, primary_range = classify_risk(primary_pct)

    label_1khp, cls_1khp, _ = classify_risk(m['pct_1khp'])

    if has_local:
        label_local, cls_local, _ = classify_risk(m['pct_local'])
        local_row_html = f"""
        <tr>
            <td><strong>Lokal referenskohort (Södra Sverige, N={m['local_n']:,})</strong></td>
            <td><strong>{html.escape(m['pct_local'])}%</strong></td>
            <td><span class="badge {cls_local}">{label_local}</span></td>
        </tr>"""
    else:
        local_row_html = """
        <tr class="muted">
            <td>Lokal referenskohort (Södra Sverige)</td>
            <td colspan="2">Ej inkluderad i denna körning</td>
        </tr>"""

    html_doc = f"""<!DOCTYPE html>
<html lang="sv">
<head>
<meta charset="UTF-8">
<title>PRS Analysrapport - {html.escape(sample_id)}</title>
<style>
  body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    color: #1f2933;
    line-height: 1.45;
    max-width: 820px;
    margin: 24px auto;
    padding: 0 20px;
    font-size: 13px;
  }}
  header {{
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    border-bottom: 2px solid #005b8f;
    padding-bottom: 12px;
    margin-bottom: 18px;
  }}
  .org-info {{ color: #52606d; font-size: 11px; }}
  .logo {{ max-height: 48px; }}
  h1 {{ font-size: 19px; color: #005b8f; margin: 0 0 4px 0; }}
  h2 {{
    font-size: 14px;
    color: #005b8f;
    border-bottom: 1px solid #d9e2ec;
    padding-bottom: 4px;
    margin-top: 22px;
    margin-bottom: 10px;
    text-transform: uppercase;
    letter-spacing: 0.4px;
  }}
  .grid-2 {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 6px 24px;
    background: #f8fafc;
    border: 1px solid #d9e2ec;
    border-radius: 4px;
    padding: 12px 16px;
  }}
  .field {{ display: flex; justify-content: space-between; border-bottom: 1px dotted #e4e7eb; padding: 2px 0; }}
  .field span:first-child {{ color: #52606d; font-weight: 600; }}
  .prs-value-box {{
    background: #f8fafc;
    border: 1px solid #d9e2ec;
    border-radius: 4px;
    padding: 10px 14px;
    margin-bottom: 12px;
    display: flex;
    justify-content: space-between;
    align-items: center;
  }}
  .prs-value-box strong {{ color: #005b8f; font-size: 14px; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 8px; }}
  th, td {{ text-align: left; padding: 8px 10px; border-bottom: 1px solid #d9e2ec; }}
  th {{ background: #f0f4f8; color: #334e68; font-weight: 600; font-size: 12px; }}
  .badge {{
    display: inline-block;
    padding: 2px 8px;
    border-radius: 4px;
    font-weight: 600;
    font-size: 12px;
  }}
  .badge.high {{ background: #fed7d7; color: #9b2c2c; }}
  .badge.mid {{ background: #e2e8f0; color: #2d3748; }}
  .badge.low {{ background: #c6f6d5; color: #22543d; }}
  .summary-box {{
    border-left: 4px solid #005b8f;
    background: #f0f7ff;
    padding: 12px 16px;
    margin-top: 14px;
  }}
  .summary-box.high {{ border-left-color: #c53030; background: #fff5f5; }}
  .summary-box.low {{ border-left-color: #2f855a; background: #f0fff4; }}
  .muted {{ color: #829ab1; font-style: italic; }}
  footer {{
    margin-top: 32px;
    padding-top: 10px;
    border-top: 1px solid #d9e2ec;
    font-size: 11px;
    color: #616e7c;
  }}
  @media print {{
    body {{ margin: 0; max-width: 100%; }}
  }}
</style>
</head>
<body>

<header>
  <div>
    <h1>Analysrapport &ndash; Polygen Riskpo&auml;ng (PRS)</h1>
    <div class="org-info">Sektionen f&ouml;r molekyl&auml;r diagnostik (SMD) &bull; Solvegatan 23B, Lund, Sk&aring;ne</div>
  </div>
  {logo_html}
</header>

<h2>Provinformation</h2>
<div class="grid-2">
  <div class="field"><span>Patientnamn:</span><span>&lt;PATIENT_NAME&gt;</span></div>
  <div class="field"><span>Prov-ID:</span><span>{html.escape(sample_id)}</span></div>
  <div class="field"><span>Personnummer:</span><span>&lt;PERSONAL_IDENTITY_NUMBER&gt;</span></div>
  <div class="field"><span>Registreringsdatum:</span><span>&lt;REGISTRATION_DATE&gt;</span></div>
  <div class="field"><span>Fr&aring;gest&auml;llning:</span><span>Kransk&auml;rlssjukdom (CAD)</span></div>
  <div class="field"><span>Provtyp:</span><span>&lt;SAMPLE_TYPE&gt;</span></div>
  <div class="field"><span>Analysmetod:</span><span>L&aring;gpass-WGS</span></div>
  <div class="field"><span>Rapportdatum:</span><span>{today}</span></div>
  <div class="field"><span>PGS-modell:</span><span>{html.escape(pgs_id)}</span></div>
  <div class="field"><span>Rapportnummer:</span><span>&lt;REPORT_ID&gt;</span></div>
</div>

<h2>Analysresultat &amp; Riskranking</h2>
<div class="prs-value-box">
  <strong>Ber&auml;knat PRS-v&auml;rde: {m['score']:.6f}</strong>
  <span style="font-size: 12px; color: #52606d;">H&auml;rkomstjusterat Z-score (Z_norm2): {m['z_norm2']:.4f}</span>
</div>

<table>
  <thead>
    <tr>
      <th>Referenspopulation</th>
      <th>PRS-v&auml;rdets percentil</th>
      <th>Riskklassificering</th>
    </tr>
  </thead>
  <tbody>
    {local_row_html}
    <tr>
      <td>Global referens 1KHP ({html.escape(m['assigned_pop'])})</td>
      <td>{m['pct_1khp']:.2f}%</td>
      <td><span class="badge {cls_1khp}">{label_1khp}</span></td>
    </tr>
  </tbody>
</table>

<div class="summary-box {primary_cls}">
  <strong>Sammanfattande bed&ouml;mning ({primary_source}):</strong><br>
  Patientens uppm&auml;tta <strong>PRS-v&auml;rde ({m['score']:.6f})</strong> motsvarar percentil <strong>{primary_pct}%</strong> &ndash; <strong>{primary_label}</strong> ({primary_range}).<br>
  <small>Genetisk h&auml;rkomstkomponent: {html.escape(m['top_3'])}</small>
</div>

<h2>Teknisk Kvalitetskontroll (Imputering)</h2>
<table>
  <thead>
    <tr>
      <th>M&auml;tparameter</th>
      <th>Uppm&auml;tt v&auml;rde</th>
      <th>Kommentar</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>Matchade varianter (SNPs)</td>
      <td>{m['variants']:,}</td>
      <td>Antal godk&auml;nda varianter fr&aring;n {html.escape(pgs_id)}</td>
    </tr>
    <tr>
      <td>Imputeringens os&auml;kerhet (GP SD)</td>
      <td>{m['sd']:.6f}</td>
      <td>95% konfidensintervall f&ouml;r PRS-v&auml;rdet: [{m['ci_low']:.6f} till {m['ci_high']:.6f}]</td>
    </tr>
  </tbody>
</table>

<footer>
  <strong>Analysbeskrivning:</strong> Polygen riskpo&auml;ng (PRS-v&auml;rde) har ber&auml;knats fr&aring;n imputerad l&aring;gpass-helgenomsekvensering (WGS) med h&auml;rkomstjustering via pgsc_calc. Percentilen anger andelen individer i referenspopulationen med ett l&auml;gre PRS-v&auml;rde &auml;n patienten. Resultatet utg&ouml;r ett statistiskt m&aring;tt p&aring; genetiska anlag och ska tolkas tillsammans med kliniska riskfaktorer. Analysen omfattas inte av ackrediteringen.<br>
  <em>Genererad via Nextflow Ancestry-Adjusted PRS Pipeline &bull; Sektionen f&ouml;r molekyl&auml;r diagnostik (SMD), Lund</em>
</footer>

</body>
</html>
"""

    with open(output_html, 'w', encoding='utf-8') as out_f:
        out_f.write(html_doc)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="SMD PRS HTML Report Generator",
        formatter_class=lambda prog: argparse.HelpFormatter(prog, width=200)
    )
    parser.add_argument('--csv', required=True, help="Output-filen (.tsv/.csv) från Perl-skriptet")
    parser.add_argument('--id', required=True, help="Prov-ID")
    parser.add_argument('--pgsid', required=True, help="PGS ID (t.ex. PGS003725)")
    parser.add_argument('--image', required=False, default="", help="Valfri sökväg till logotyp (.svg/.png/.jpg)")
    parser.add_argument('--output', required=True, help="Utfil (.html)")
    args = parser.parse_args()

    generate_html(args.csv, args.id, args.pgsid, args.output, args.image)
