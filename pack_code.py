import os

def print_project_context(startpath):
    # 不需要读取的文件类型或目录
    ignore_dirs = {'.git', '__pycache__', 'venv', 'xrd_env', 'References', 'All_CIFs'} 
    ignore_exts = {'.pyc', '.cif', '.png', '.jpg', '.csv'}

    print(f"Project Root: {startpath}\n")
    print("="*40)
    print("DIRECTORY STRUCTURE")
    print("="*40)

    # 1. 打印目录树
    for root, dirs, files in os.walk(startpath):
        dirs[:] = [d for d in dirs if d not in ignore_dirs]
        level = root.replace(startpath, '').count(os.sep)
        indent = ' ' * 4 * (level)
        print(f'{indent}{os.path.basename(root)}/')
        subindent = ' ' * 4 * (level + 1)
        for f in files:
            if not any(f.endswith(ext) for ext in ignore_exts):
                print(f'{subindent}{f}')

    print("\n" + "="*40)
    print("FILE CONTENTS")
    print("="*40)

    # 2. 打印 Python 文件内容
    for root, dirs, files in os.walk(startpath):
        dirs[:] = [d for d in dirs if d not in ignore_dirs]
        for f in files:
            if f.endswith('.py'):
                filepath = os.path.join(root, f)
                print(f"\n--- START FILE: {filepath} ---")
                try:
                    with open(filepath, 'r', encoding='utf-8') as file:
                        print(file.read())
                except Exception as e:
                    print(f"Error reading file: {e}")
                print(f"--- END FILE: {filepath} ---\n")

if __name__ == "__main__":
    # '.' 代表当前目录，你可以改为绝对路径
    print_project_context('.')
