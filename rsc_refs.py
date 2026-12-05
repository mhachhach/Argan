"""Convert author-year Springer-style reference strings to RSC style."""
import re
JR = re.compile(r'^(?P<auth>.+?) \((?P<yr>\d{4})\) (?P<title>.+?)\. (?P<jour>[A-Z][^:]*?) (?P<vol>\d+[A-Za-z]?(?:\(\d+\))?):(?P<pg>[\w–\-]+)\.?(?: (?P<doi>https://doi\.org/\S+))?$')
GEN = re.compile(r'^(?P<auth>.+?) \((?P<yr>\d{4})\) (?P<rest>.+)$')

def _initials(ini):
    return '-'.join('.'.join(part) + '.' for part in ini.split('-'))

def authors(a):
    a = a.strip()
    etal = a.endswith('et al.')
    if etal: a = a[:-len('et al.')].rstrip(', ')
    out = []
    for name in [x.strip() for x in a.split(', ') if x.strip()]:
        m = re.match(r'^(?P<sur>.+?) (?P<ini>[A-Z](?:[A-Z]|-[A-Z])*)$', name)
        out.append(f"{_initials(m['ini'])} {m['sur']}" if m else name)
    if etal: return ', '.join(out) + ' et al.'
    return out[0] if len(out) == 1 else ', '.join(out[:-1]) + ' and ' + out[-1]

ABBR = {'J Agric Food Res': 'J. Agric. Food Res.', 'Trop Anim Health Prod': 'Trop. Anim. Health Prod.',
 'Energy Convers Manag': 'Energy Convers. Manage.', 'BioEnergy Res': 'BioEnergy Res.',
 'Int J Recycl Org Waste Agric': 'Int. J. Recycl. Org. Waste Agric.', 'Food Chem': 'Food Chem.',
 'Int J Mol Sci': 'Int. J. Mol. Sci.', 'Turk J Vet Anim Sci': 'Turk. J. Vet. Anim. Sci.',
 'ACS Sustain Chem Eng': 'ACS Sustainable Chem. Eng.', 'Phytochem Anal': 'Phytochem. Anal.',
 'Rev Environ Sci Biotechnol': 'Rev. Environ. Sci. Bio/Technol.', 'Biotechnol Biofuels Bioprod': 'Biotechnol. Biofuels Bioprod.',
 'Renew Energy': 'Renewable Energy', 'React Kinet Mech Catal': 'React. Kinet., Mech. Catal.', 'Waste Manag': 'Waste Manage.',
 'Water Sci Technol': 'Water Sci. Technol.', 'Int J Life Cycle Assess': 'Int. J. Life Cycle Assess.', 'Chem Eng': 'Chem. Eng.',
 'Food Bioprod Process': 'Food Bioprod. Process.', 'J Clean Prod': 'J. Cleaner Prod.', 'Sci Total Environ': 'Sci. Total Environ.',
 'J Environ Manage': 'J. Environ. Manage.'}

def _web(rest):
    acc = re.search(r'\s*Accessed (.+?)\.?$', rest)
    url = re.search(r'(https?://\S+?)\.?(?:\s|$)', rest)
    body = rest
    if acc: body = body[:acc.start()]
    if url: body = body.replace(url.group(1), '')
    body = re.sub(r'[\s.]+$', '', body)
    out = body
    return out, (url.group(1) if url else None), (acc.group(1) if acc else None)

def rsc(r):
    m = JR.match(r)
    if m:
        vol = re.sub(r'\(\d+\)', '', m['vol'])
        s = f"{authors(m['auth'])}, §{ABBR.get(m['jour'], m['jour'])}§, {m['yr']}, **{vol}**, {m['pg']}"
        return s + (f", {m['doi']}." if m['doi'] else '.')
    m = GEN.match(r)
    if not m: return r
    org = any(k in m['auth'] for k in ('ISO', 'IPCC', 'AACE', 'Tridge', 'Kherba', 'PwC', 'Equal Times', 'IFI', 'S&P', 'Chemical Engineering'))
    au = m['auth'] if org else authors(m['auth'])
    body, url, acc = _web(m['rest'])
    out = f"{au}, {body}, {m['yr']}"
    if url: out += f", {url}"
    if acc: out += f" (accessed {acc})"
    return out + '.'
