"""
Access to network databases.
"""


def omnipath_universe(**kwargs):
    """
    Access generic networks from OmniPath.
    """

    # Importing the client contacts its server; wait until data is requested.
    import omnipath as op

    return op.interactions.PostTranslational.get(**kwargs)


