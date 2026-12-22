from common import *
import release_hash as h
assert h.area=='trees'
# During staging, only cache static data. Terminal pass also covers all late products.
h.patterns['trees']+=""" s4/*/place_*/q*/*.afa s4/*/place_*/q*/*.faa s4/*/place_*/q*/qa.tsv s4/*/place_*/q*/*.json s4/*/place_*/map.hmm s4/*/place_*/ref.sto s4/*/*.ufboot s4/*/*/*.ufboot s4/hosts/*/*/*.ufboot s5/nar/*/*.ufboot s4/hosts/host_plate.svg s4/hosts/*/*/columns.tsv """
if 'pre' in sys.argv:
 h.patterns['trees']=' '.join(x for x in h.patterns['trees'].split() if not(x.endswith(('.json','.parquet','.treefile','.ufboot','.iqtree','.svg'))))
if __name__=='__main__':h.main()
