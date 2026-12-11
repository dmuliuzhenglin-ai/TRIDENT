# -*- coding: utf-8 -*-
import ssl, urllib.request, re
ctx = ssl._create_unverified_context()
for acc in ['GSE343704', 'GSE343941']:
    num = acc[3:]
    prefix = 'GSE' + num[:3] + 'nnn'
    base = 'https://ftp.ncbi.nlm.nih.gov/geo/series/' + prefix + '/' + acc + '/suppl/'
    try:
        d = urllib.request.urlopen(base, timeout=20, context=ctx).read().decode()
        print('====', acc)
        print('\n'.join(re.findall(r'href="([^"]+)"', d)))
    except Exception as e:
        print(acc, 'ERR', repr(e)[:100])
