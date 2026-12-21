class GPDT:
    def __init__(self, nid_cp_cd_ps, xyz):
        self.nid_cp_cd_ps = nid_cp_cd_ps
        self.xyz = xyz

    def get_stats(self, short=True):
        return str(self)

    def __repr__(self):
        return 'GPDT(nid_cp_cd_ps, xyz); nnodes=%s\n' % (self.xyz.shape[0])


class BGPDT:
    def __init__(self, cd, xyz,
                 internal_id=None,
                 nid=None,
                 dof_type=None,
                 ps=None,
                 boundary_grid_id=None):
        self.nid_cp_cd_ps = cd
        self.cd = cd
        self.xyz = xyz
        self.internal_id = internal_id
        self.nid = nid
        self.dof_type = dof_type
        self.ps = ps
        self.boundary_grid_id = boundary_grid_id

    def get_stats(self, short=True):
        return str(self)

    def __repr__(self):
        return 'BGPDT(cd, xyz); nnodes=%s\n' % (self.xyz.shape[0])
