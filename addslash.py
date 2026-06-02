def slash(file_path: str) -> str:
    """
    Double the backslashes in a Windows file path string.
    
    Args:
        file_path (str): Input file path string, either raw (r'path') or regular string
        
    Returns:
        str: String with backslashes doubled, properly escaped
    """
    # First, convert to raw string representation to handle escape sequences
    raw_path = file_path.encode('unicode_escape').decode('utf-8')
    # Then replace single backslashes with double backslashes
    return raw_path

