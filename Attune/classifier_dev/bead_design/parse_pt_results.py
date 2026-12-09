import zipfile, csv, re, sys
import xml.etree.ElementTree as ET
zips = ['//sosiknas1/Lab_data/Attune/service_PT_logs/AttuneServiceLogs_2026-12-08_11-23-39.zip',
        '//sosiknas1/Lab_data/Attune/service_PT_logs/AttuneServiceLogs_2026-12-08_16-09-36.zip']
chans = ['FSC','SSC','BL1','BL2','BL3','GL1','GL2','GL3','GL4']
fields = ['PMTV','DeltaPMTV','TargetMFI','MeasuredMFI','RobustCV','QuantumEfficiency','Background','Linearity','LaserDelay','AreaScalingFactor','TestResultPassed']
out = open(sys.argv[1], 'w', newline='')
w = csv.writer(out)
w.writerow(['folder','type','date_run','is_baseline','baseline_id','lot','sw','passed','flowrate'] + [f'{c}_{f}' for c in chans for f in fields])
seen = set(); n = 0
for z in zips:
    with zipfile.ZipFile(z) as Z:
        for name in Z.namelist():
            if not name.endswith('Results.xml'): continue
            folder = name.split('/')[-1].replace('Results.xml', '')
            if folder in seen: continue
            seen.add(folder)
            root = ET.fromstring(Z.read(name))
            a = root.attrib
            for fr in root.findall('FlowRate'):
                ch = {c.attrib.get('ShortName_PnN'): c.attrib for c in fr.findall('PerformanceTestChannel')}
                row = [folder, folder[:2], a.get('DateRun'), a.get('IsBaseline'), a.get('BaselineTestId'), a.get('BeadlotDefinitionId'), a.get('SWVersion'), a.get('TestResultPassed'), fr.attrib.get('Rate')]
                for c in chans:
                    for f in fields: row.append(ch.get(c, {}).get(f, ''))
                w.writerow(row); n += 1
out.close(); print(len(seen), 'tests,', n, 'rows')
