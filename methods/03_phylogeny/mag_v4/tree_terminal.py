from common import *
from post import waitstage
import tree_hash as t
for s in 'combine_atlas topology_host topology_nitrate prime_trees host_plate stable_last'.split():
 waitstage(s)
t.h.main()
