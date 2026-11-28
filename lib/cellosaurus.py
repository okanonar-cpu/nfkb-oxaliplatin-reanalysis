"""Cellosaurus record parsing shared by the source check and the MSI annotation."""
import re


def accession(text):
    m = re.search(r'^AC\s+(CVCL_[A-Za-z0-9]+)', text, re.M)
    return m.group(1) if m else ''


def msi_call(text):
    """Return (call, raw) from the 'Microsatellite instability' comment lines."""
    lines = re.findall(r'^CC\s+Microsatellite instability:\s*(.*)$', text, re.M)
    mss = any('Stable (MSS)' in x for x in lines)
    high = any('MSI-high' in x for x in lines)
    low = any('MSI-low' in x for x in lines)
    call = ('MSS' if mss and not (high or low) else
            'MSI-H' if high and not (mss or low) else 'unknown')
    return call, ' | '.join(lines)
